# Changelog

All notable changes to CRISPRme are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). From 2.10.0
the version numbers follow the version policy of `docs/RELEASING.md`, not Semantic Versioning:
CRISPRme shares its major.minor with CRISPRitz, and a breaking change in either package bumps
the minor of both.

When cutting a release, move items out of `[Unreleased]` into a new dated
version section and update the link-reference footer. See `docs/RELEASING.md`
and the `release-crisprme` skill.

## [Unreleased]

## [2.10.3] - 2026-12-26

### Added

- **`oligo_library.py` refuses a `--ref-scores` table that matches nothing.** Both
  coordinate conventions are tried and now both chromosome namings (`1` against `chr1`
  joined nothing at all). If after that not one reference site matched, the table is not
  about this run — and the pool that results has **no internal control at any site**,
  while looking exactly like a pool whose references all scored low: the build exits 0,
  the header says `0 reference`, and `oligo_library_check`'s D9 passes *because* having no
  reference members satisfies it. Measured: stripping the `chr` prefix from the worked
  run's table takes it from 236 members with 102 reference to **127 with none**, green on
  both tools. A partial join below half now warns for the same reason.

- **The pool's header records the reference gate**, which is the one input that changes
  *who is in the pool*: `--ref-scores` is worth **12 members** on the worked run
  (236 against 224), and the header named only `--scores`, so the precondition travelled
  by email rather than with the order. A build with no gate says so too.

- **`oligo_library.py --vendor-csv`** — the order itself: `Name,Sequence,Length_nt`, one
  row per member, the sequence being `reverse_oligo`. The `.tsv` is the record; what a
  vendor takes is two columns, and turning one into the other was the last step of the job
  and the only one left to the reader — who has to know that `reverse_oligo` is the column
  to order and that `forward_oligo` is **one** universal primer, not one per member. The
  line it prints says both.

- **The pool's header states its column conventions** — that `target_start` is 1-based
  while the integrated table's is 0-based, that `n_carriers` counts samples in the search's
  own panel and carries no denominator, what each `allele` value means, and what `notes`
  can hold. A column of bare numbers invites the wrong unit.

- **Three more things `oligo_library_check.py` would have passed.** It is the auditor
  shipped to catch the builder being wrong, so "the builder would never emit that" is not
  an answer — the pools it exists to read come from other tools. A pool with an `N` in an
  oligo or a barcode scored full marks: an ambiguity code is 4ⁿ molecules under one name
  and one barcode, and the builder refuses one (`D7`). Two members with the identical
  integrant scored full marks: the read *is* the sequence, so they split one molecule's
  reads between two names, and the builder collapses them (`D2d`). An empty pool scored
  full marks on the way to an uncaught `ValueError` from `min()` over no pairs; it is now
  refused, because no members is not a pool that passed.

- **A pool written in lower case is the same pool.** The vendor-CSV path uppercased; the
  FASTA path and our own TSV's `barcode` / `integrant` / `reverse_oligo` columns did not,
  so the same molecules were diagnosed as `D3 ... GC in [0.40, 0.60] FAIL 0.000-0.000`
  and a geometry that does not match — a wrong answer with a confident label on a file
  that is fine.

- **`oligo_library_check.py` checks that two molecules do not share a name** (`D2c`). The
  name is the only handle the vendor, the plate map and the sequencing readout share; a
  delivered pool once had **219 members under 207 names**. The builder has refused this
  since earlier in this release, but a pool from another tool still had to be checked.

- **The `precomputed` vintage self-test says what it examined.** `precomputed_refusal`
  returns "no objection" for four different reasons and only one of them is *fine*; run by
  hand — which the documents invite, because the archive name is not a test of vintage —
  a path that is not a working directory, a mistyped panel name, and a sites-only kit all
  exited 0 in silence, while `docs/PRECOMPUTED_INDEXES.md` and `docs/TROUBLESHOOTING.md`
  both said silence means it is fine. Each outcome now names itself, and `OK:` names both
  windows it compared.

- **`scripts/oligo_library_check.py`** — reads an oligo pool back and checks it, item by
  item, against the assay's stated spec: barcode length, pairwise Hamming, GC, homopolymer
  runs inside the barcode *and across both junctions*, restriction sites on either strand
  of every oligo and sense cassette, oligo length, the read layout, the exact construction,
  the reference gate, and the controls. It reads only the delivered file, so a pool can be
  audited without trusting the tool that built it — and it accepts a vendor order
  (`Name,Sequence` CSV or FASTA) as well as this project's TSV, so a pool from *another*
  tool can be audited at all. A record not in the assay's geometry is refused by name
  rather than mis-sliced, because the barcode is recovered by position. Exit 1 if any
  required check fails. This is how the four defects above were found.

- **`oligo_library.py --reserve-barcodes`** — a pool that is already ordered, which this
  run must extend rather than compete with. Barcodes are a deterministic function of each
  candidate's identity, so two pools designed independently give the same molecule two
  different barcodes: measured on a real pair, **174 integrants were in both pools and not
  one shared a barcode**, the closest cross-pool pair being Hamming 3 against a spec of 5 —
  neither mixable nor demultiplexable against one map. A returning molecule now keeps the
  barcode it was ordered under and every new one is held at `--min-distance` from all of
  them. `_check()` also now audits the distance **actually achieved**, including any
  adopted barcode, instead of trusting the one requested.

- **The minor-allele frequency, stated rather than duplicated.** The score legend and
  the README now give it as `1 − AF` wherever `AF > 0.5`, with what that means: the
  *reference* genome carries the minor allele there, so the off-target sits on most of
  the panel's chromosomes and a reference-only reading understates it; at `AF = 1` no
  panel sample carries the reference allele at all. Measured on a real genome-wide run,
  that is **843 of 76,891 rows (1.1%)** above 0.5, 40 at ≥ 0.99 and 9 at exactly 1.0 —
  so a `MAF` column would have repeated `AF` on **98.9%** of rows, which is why it is a
  sentence and not a column.

### Fixed

- **`oligo_library_check.py` hard-failed an order for a site no barcode can remove.**
  `METHODS.md` and the builder state the rule — only a hit **touching the barcode** is the
  barcode's to fix; one wholly inside the integrant is the genome's, and one straddling the
  integrant and a *constant handle* is equally beyond reach, because the barcode sits 20+ nt
  away. The checker, new in this release, bucketed anything that was not exactly
  `target` or `barcode` as "created AT a junction by the barcode — fixable by choosing
  another barcode", so an integrant ending `TTAATTA` (the reverse handle ends `…GATCT`,
  completing PacI across the boundary) failed `D5-junc` and `J6` against an instruction
  nothing could satisfy, while the genuinely undesignable site was reported as `0`. It now
  classifies exactly as the builder does.

- **The checker counted one restriction site up to eight times.** It scanned the ordered
  oligo *and* the sense cassette — which is the oligo's own reverse complement — searched
  for each site *and* its reverse complement, and listed `BsmBI` and `BsmBI_rc` as separate
  enzymes. One PacI wholly inside one integrant read as `4`. It now scans one frame once.

- **The length distribution described the candidate stream, not the pool.** It was counted
  at the length test, which runs *before* the reference gate and before deduplication, so
  the transcript named two lengths no member in the file had and said `161` where the file
  holds `127` — and contradicted the mixed-length `WARNING` printed two lines below it from
  the rows themselves. Both lines now come from the finished pool.

- **An unaligned `--extra-targets` nomination is no longer labelled `reference`.** It took
  its allele from the input file, which commonly says `REF`; the header had been fixed to
  break the unaligned out as their own category, but the per-row `allele` column had not,
  so the delivered file's column read **111 reference** two lines under a header saying
  **102**. An unaligned target has no alignment, so it is neither a site's reference
  counterpart nor an alternative allele at one: the column now says `unspecified`.

- **`--extra-targets` silently rewrote a sequence that was not DNA.** It stripped every
  character outside `ACGTN`, so a `U` vanished (an RNA target became a *different, shorter*
  DNA molecule under the same name and barcode) and an IUPAC `R` or `Y` vanished likewise —
  while the flanks path refuses both. An `N` is worse: it is not one molecule but a mixture
  of 4ⁿ, ordered under one name. Non-DNA is now refused by name, with the character named.

- **The guide's own reference on-target shipped labelled as an alternative allele at
  another locus.** Two candidates with an identical integrant are one molecule, and the
  surviving *row* is the only thing that says what it is — it was whichever was read first.
  On the worked run that put the reference on-target (52 carriers, no variant) into the
  pool as `chr7_66994207_alt`, `alternative`, requiring a variant **27** people carry: true
  of one identity of that molecule, false of the one that holds in everybody. The survivor
  is now the identity with the fewest preconditions — a control, then a reference allele,
  then input order — and the collapsed row's **allele** is named in `notes`, not just its
  coordinate.

- **`--min-score` waved through every member it could not compare.** The score table is
  keyed on a variant set, so a reference counterpart never has a row, and
  `float("nan") < threshold` is `False`: 102 of 236 members passed a header reading
  `FILTERED at crispr_bulge >= 0.4` with nothing compared and nothing said. Keeping them is
  right — the reference gate is what judges them — and they are now counted and said;
  an *alternative* with no score is skipped with that as the reason.

- **`--reserve-barcodes` could silently re-barcode a molecule already in a freezer.** From
  a vendor order the barcode is recovered **by position**, so a file whose target barcode
  is not `--barcode-length` (the paper's 9 against this lab's 14) slices into the target:
  the derived integrant matches no member, every returning molecule quietly draws a second
  barcode, and the only sign was a number nobody computed. A reserved pool that adopts
  nothing now says so and names the likely cause, and each adopted member says
  `ALREADY-ORDERED` in its own `notes` rather than only in a total at the top of the file.

- **`--avoid` replaces the default site list; now it says so.** The help read "Default: the
  vector's cloning sites", and the natural reading of the flag is "also avoid this" — so a
  pool cloned by BsmBI Golden Gate, built with `--avoid EcoRI=GAATTC`, was never checked
  for BsmBI, and its header said so only by omission. Dropping a default is now announced.

- **Only the paper's geometry claims the paper's arithmetic.** `--preset generic` supplies
  none, and the header printed `the integrant is 0 nt -- 3 nt upstream + 20 nt
  protospacer + 3 nt PAM + 6 nt downstream` under a heading reading *THE GEOMETRY IS THE
  PAPER'S*, describing a pool that does not exist in the file a vendor is sent.

- **A test that could not fail, and five branches no test reached.** The guard for
  `--reserve-barcodes`' own promise — that a new barcode is held clear of every reserved
  one — asserted a Hamming distance that one reserved barcode and a hash-derived 14-mer
  satisfy by chance: deleting `reserved=` from the generator call left all 68 tests green.
  It now reserves the draw the generator would otherwise make. Also now covered: the
  adopted-barcode NOTE's *junction* half (a barcode can be fine in isolation and wrong
  against this integrant — the whole reason the generator takes a context), the
  `sites_only` exemption, the escape for an install whose own CRISPRitz is the old one,
  and `oligo_library_check`'s too-short-to-hold-a-barcode refusal. The 9 nt capacity
  ceiling is pinned at both ends (carries 103, refuses at 104) instead of only at 200,
  where it could drift anywhere underneath.

- **Eight tests never ran when their file was run directly.** `if __name__ == "__main__"`
  sat mid-file in `test_oligo_library.py` and `test_indel_window.py`, with test classes
  defined below it: `python3 test_oligo_library.py` collected 65 of 70. CI was unaffected
  (it uses `python -m unittest`), so nothing was unverified — but the two numbers disagreed
  for anyone checking by hand.

- **The output file's own header miscounted the reference members.** The unaligned
  targets of `--extra-targets` take their allele from that file, which commonly says
  `REF`, and the header folded them into the reference count: a delivered pool declared
  "111 reference" when 102 were reference counterparts and 9 were unaligned nominations
  with no alignment and no site. A reader counted internal controls they did not have.
  The header now breaks out all three, and says plainly when `crispr_bulge` and
  `above_threshold` are unpopulated for want of a `--scores` companion.

- **A haplotype that deletes its whole window was counted as "does not bear the target".**
  The bearing test ran before the has-a-sequence test, so 10 of 1,257 rows on the worked
  run were labelled for a property they could not have had, and the ALT arithmetic in the
  documents came out 10 short of the flanks file. They are now counted as
  `no-sequence-in-the-fasta`, and 1,061 ALT - 934 = 127 bearing closes against the file.

- **The build transcript now reconciles.** The first line counts the FASTA's sequences
  while the loop reads the TSV's rows, and the two differ whenever a haplotype deletes its
  whole window (10 of 1,257 on the worked run) -- so the printed skips could not be made to
  add up to the member count. A reviewer auditing the numbers concluded a skip count must
  be wrong when it was right. A balance line now states
  `N flank row(s) read - N skipped + N unaligned - N collapsed = N member(s)`, which closes
  by construction.

- **METHODS and the validation-panel vignette now say that a score is not a carrier.**
  A site can be reported with a real alignment and a real score over a haplotype **nobody
  has**: the variant-aware search assembles it from a genome coding each position's ALT
  independently, which is sound for finding candidates and silent about cis. Measured on
  the worked run, `chr14:105863456` scores 0.0032 over an alignment needing **18 variants**
  — the sequence reconstructs from hg38 plus those 18 base for base — and of the **723
  observed ALT haplotypes** there (of 734 rows: 723 haplotypes, the reference, and 10
  whose window the variant deletes), **none** carries the combination; the closest carries
  **5 of 18**, in one person. Only the per-haplotype enumeration tells the two apart, and
  a panel that confuses them tells a wet lab that an off-target exists in people when it
  does not. The pool builder declines to emit such a target and says why; a stand-in assay
  may still legitimately test it, which is the experimenter's call to make knowingly.

- **A search read a stale variant store without a word of warning, and under-reported.**
  CRISPRitz 2.9.1 and earlier wrote the SNP dictionary with a plain assignment keyed on
  `"<chrom>,<pos>"`, so where a VCF writes a position on **several records** — what
  `bcftools norm -m -any` produces, and the form every published panel is normalised to —
  each record overwrote the one before and **only the last ALT survived**. (A record
  listing several ALTs on *one* line was always split correctly.) CRISPRitz 2.10.0 merges
  instead, this project has pinned it since, and the whole index set was **rebuilt with it
  on 2026-11-14/15 and published on 2026-11-18** — so a download today gives the fixed
  data: `list_available_downloads("index")` catalogues only the rebuilt archives, which
  carry the guide length in their names (`20-NRR_3_hg38+hg38_HGDP1kGP`, index format 2),
  though a legacy name passed to `--index-name` still fetches the older one with a note.
  The name is **not** a vintage test — `index_fit.index_name` derives that prefix from the
  guide length, so a locally built index over an older enrichment takes it too, which is
  why the check reads the indel logs instead. What was unprotected is an install
  made **before** that rebuild, or a working directory assembled from one: a search reading
  a prebuilt index skips enrichment entirely, and the only check that read an enrichment's
  vintage ran on the enrich path, so such a store was searched with no warning at all.
  Measured on the two builds of the same
  HGDP + 1000 Genomes panel: **125,180,264 records against 127,666,429**, the earlier a
  strict **subset** — zero positions carrying more than one record on the whole of chr21,
  against 36,841 extra records in the later. A search on the earlier loses every other ALT
  at such a position and every haplotype that needs one.
  A search now reads the vintage on the precomputed path too, off the dataset's own indel
  logs, which need no VCF (25/27 is 2.9.1 and earlier; 30/30 is 2.10.0), and **refuses**,
  naming the stores to replace. It removes **nothing**: a shipped store may be shared
  between working directories and its archive may be the only other copy, so the removal
  is the user's to make. `indel_window.py precomputed <workdir> <genome> <dataset>` runs
  the same check by hand.
  **The rule is now uniform and the docs say it**: you cannot search an index published
  before the 2.10.0 rebuild. `README.md` (Upgrading from 2.8.1 and the conda update
  note), `install/README.md`, `docs/TROUBLESHOOTING.md` §12 and §16 and the HuggingFace
  data README all said such a folder "is still searched, with its limits"; they now say it
  is refused, and why. `docs/PRECOMPUTED_INDEXES.md` opens with it, and
  `docs/TROUBLESHOOTING.md` §18 is the message's own page. Nothing is deleted for the
  user, in any of them.
  The docstring of `genotype_store_source.alleles()` claimed every multiallelic position
  in a store is a set of separate records; that is true of a 2.10.0 store and false of an
  earlier one, and it is the sentence that would stop someone investigating. Corrected,
  with the measurement.

- **`oligo_library.py`'s reference gate never ran, and its barcodes ignored their
  neighbours.** Four defects, found by comparing a pool this script built against one an
  independent group designed from the same candidate list — member by member — and all
  four reproduced on a real 12,246,559-row search.
  **The reference gate was unreachable.** The bearing test ran first and discarded any row
  not spelling the row's *displayed* protospacer, which a reference row at a
  variant-created site always fails — the very fact the counterpart exists to measure. So
  `--ref-scores` could not admit such a row at all: on the delivered run the same build
  with and without it was byte-identical.
  **75 of 181 sites shipped with no internal control**, among them a site one mismatch
  from the guide carried by 27 samples. A reference row is now judged on its own
  `CRISPR_BULGE_score_REF`, as the rule always said; an ALT haplotype that cannot be
  edited is still dropped; and with no score table a non-bearing reference row is skipped
  and *said*, rather than admitting the reference half of the run.
  **Barcodes were checked in isolation and ordered in context.** A barcode sits between
  the target and a constant handle, so a homopolymer run or a restriction site forming
  **across** either junction is the barcode's to avoid. Checking the barcode alone left a
  delivered pool with **91** over-long runs at its junctions and one BsmBI site — the only
  restriction site in the whole pool. Context can only reject a draw, never reorder the
  stream, so a run without it is byte-identical to before.
  **A junction-made site was reported as genomic.** That BsmBI site was logged as being
  in the integrant's own genomic DNA, "check this one by hand". It was not: it straddled
  the boundary, and a different barcode removes it. A site **wholly inside** an integrant
  still gets that note; one that straddles is now a hard error.
  **Twelve members shared a name with a different molecule** — 219 members under 207 names,
  because only barcodes were checked for uniqueness. Names now carry the haplotype where a
  base name is claimed more than once, and a duplicate is refused.
  On that run the pool goes from 219 members to **230**, meets 21 of 21 stated
  requirements where it met 18, and contains 185 of the other design's 191 oligos where it
  contained 174.


- **`AF` named two different shapes, and nothing said so.** The 2.10.2 rename
  `MAF` → `AF` was right — it is the alternate-allele frequency and a real run reaches
  0.93, which a minor-allele frequency cannot — but it created a collision the old
  names had hidden. In the curated table and its downloads `AF` is a **single number**,
  the minimum over the row's variants; in `observed_haplotypes.tsv` it is **one value
  per variant**, comma-joined in the same order as that row's `Variant_info_genome`.
  Verified on a real run: the two are exactly parallel on **1,675 of 1,675 rows**, and
  the curated value equals the minimum of the companion's list for the same haplotype
  on **435 of 444** matched rows (the other 9 differ only by `%.2e` display rounding).
  The README had claimed the companion "already called the same quantity `AF`", which
  invited a reader to treat the columns as interchangeable. Both headers and the README
  now state the shapes and their relationship. The raw `integrated_results.tsv` still
  calls the per-variant list `Variant_MAF_(...)`; that name is the misnomer the rename
  corrected downstream, and it is left alone because renaming a search-written column
  is a change to the search.
- **`--no-maf` named a column that no longer exists** — its help read "Omit the MAF
  column entirely", user-facing in `generate-report --help`. The flag keeps its name
  for CLI compatibility; the help now says it drops the `AF` column, and says why the
  two differ.

## [2.10.2] - 2026-12-21

### Added

- **The CRISPR-Bulge model is served from HuggingFace**, the same repo the indexes
  come from, instead of only from the third-party GitHub repo it is published in.
  It was the one artifact of an install not fetched from HF — and it is the model the
  whole report ranks on, so a new install's ML score depended on someone else's
  repository staying up, reachable and un-force-pushed. The mirror is the tree at the
  pinned commit, verified file-by-file against a clone (310 files, 21 `.h5` weights,
  every checksum equal), MIT, © 2024 Orenstein Lab, its LICENSE beside it. The SHA-256
  is pinned in `scorer_env.py`, not read from the download: a tree that does not match
  is refused and nothing is unpacked, because wrong weights would score *silently* —
  the numbers would merely be different. Any miss falls back to the upstream clone, so
  the mirror can only make an install more likely to succeed. Verified in CI's clean
  container: the mirrored model computes scores bit-identical to the clone's.

- **`observed_haplotypes.tsv` is now the single per-haplotype file the report
  carries**, and it gained the scorer's `above_threshold`, a never-blank
  `score_status`, and the haplotype's rank within its own site — joined from
  `haplotype_scores.py`, never recomputed, so the risk and the people who carry it
  are on one row. The separately bundled `haplotype_scores_top1000.tsv` is gone: it
  was the same rows over the same sites under another name. The whole-run scored
  companion still goes beside the results, where it covers the genome (130,034 sites)
  rather than what the report shows.
- **`observed_haplotypes.tsv` now holds every observed haplotype**, including the
  sites that have only one. It used to skip any site with a single observed
  haplotype — on the shipped example report that was **471 of its 646 sites**, each a
  real haplotype carried by real people and present in no download at all, while the
  button offering it read "Download all observed haplotypes". The per-site modal and
  its "N other observed haplotypes" link still require two, because a lone haplotype
  has no *others* to compare; the file does not.
- **The per-haplotype scored companion is written for every run**, and the shareable
  report folds a top-1000-scoped copy of it into `observed_haplotypes.tsv` rather than
  bundling it separately. Neither existing product answered "every
  ALT haplotype, with a score and a reason where there is none": `integrated_results`
  keeps one representative per site per axis, and the observed-haplotypes companion
  expanded a site only where it carried ≥ 2 haplotypes **and** it was among the report's
  top-1000 (both limits are gone, see below), where the scored companion covers 130,034
  sites. The copy folded into the report is scoped because the
  whole-run file is 627 MB against a ~5 MB report. Best-effort like every
  supplementary artifact here (a finished search is never failed by a companion, and a
  partial file is removed rather than left to read as complete);
  `CRISPRME_SKIP_HAPLOTYPE_SCORES=1` turns the whole-run file off, which costs about
  1.9 GB peak and two minutes for one guide genome-wide.
- `scripts/haplotype_scores.py`: a per-haplotype scored companion — one row per
  site × haplotype × alignment frame, each carrying a score and a never-blank
  `score_status`. Answers "give me every ALT above a threshold, not one
  representative per site": each of the existing per-site products collapses the
  observed haplotypes by a different key (score per axis, variant set, carrier
  count); the observed-haplotypes companion does carry both scores per haplotype
  but (before 2.10.2) only at sites with two or more distinct haplotypes, and none of
  them carries a never-blank status, a roll-up computed before a cap, or a
  reconciliation against the site's own reported alignment. Written as a companion
  file rather than extra columns because both scorers address the results row by
  negative index, so a trailing column silently corrupts every variant row's score.
  Carriers are reported with their zygosity, population and superpopulation and are
  never used to rank or filter. `--targets` restricts the file to a curated list and
  reconciles each site's own reported haplotype against the ones written, reporting
  the sites it could not cover rather than returning a shorter file in silence.
- `Phase` in the report: the scan's CONFIRMED/PUTATIVE label, joined from the
  companion the scan already writes instead of recomputing it. CONFIRMED means a
  real phased same-phase-set cis relationship; PUTATIVE means unphased or
  cross-phase-set. The column previously read `NA` on every row.
- `scripts/validation_panel.py`: one file with everything a site needs to be
  tested — one row per site × haplotype, carrying the score and `above_threshold`,
  the variant set, CONFIRMED/PUTATIVE phase, the carriers with their denominator
  and the ones whose ID a repository can be searched by, the flanking sequence,
  gene/COSMIC/regulatory context, and a `suggested_assay` that states what each
  row is eligible for rather than which assay to run. It composes the tools that
  own each number and never recomputes them, so it cannot disagree with them.
  Three kinds of absence are distinguished and none of them is blank: an input you
  did not give, an input with no matching row, and a reference flank that carries
  no variants for a variant-keyed table to match.
- `scripts/carrier_roster.py`: which named individuals carry a haplotype that
  BEARS an off-target, so a cell line can be bought rather than engineered.
  Zygosity is reported, never ranked — a heterozygous carrier is as usable as a
  homozygous one — and every count is quoted against the panel size.
- `extract-flanks` reads genotypes from the run's own Tier-1 phased genotype
  store and phased indel store when the dataset's VCFs are not on disk. The
  documented install ships a prebuilt index and not the VCFs, so the whole
  validation path — flanks, roster, panel — now runs on what the
  download gives you, with no second download. Verified against the VCFs it
  stands in for on a real panel of 4,091 samples: the FASTA byte-identical, and
  every TSV column but `notes` identical. The stores keep no FILTER column, so a
  window's non-PASS records are reported as unknown rather than as an empty list,
  and `--include-filtered` is refused against a store instead of quietly writing
  a PASS-only sequence under a flag that promises otherwise.
- `carrier_zygosity` companion: the per-haplotype carrier zygosity the enumerator
  already computed, which was collapsed before it could be written — two
  identical slots of a homozygous carrier became one.
- **`observed_haplotypes.tsv` carries BOTH alignments, one per scorer** —
  `Aligned_protospacer+PAM_CRISPR_Bulge` joins the existing
  `Aligned_protospacer+PAM`, inserted beside it rather than appended, so the
  schema goes **21 to 22 columns**. The file held two scores and one alignment,
  the CFD one, so the CRISPR-Bulge number sat next to an alignment that did not
  produce it whenever the two aligners placed the haplotype differently —
  measured on a real genome-wide run, 624 of 992 rows carry both scores and the
  two alignments genuinely differ on **256 of them (41%)**, and the best
  CRISPR-Bulge observation's alignment was discarded outright whenever a CFD
  axis existed. The existing column keeps its name and its meaning, so anything
  reading by name is unaffected; nothing in the tree reads the alignment by
  position (`validation_panel` and `carrier_roster` were both checked). The
  per-site modal shows both the same way, each beside its own score and both in
  monospace.
- **A "Limitations of this analysis" block in the inputs card**, generated from
  the run's own `.Params.txt` budget rather than hardcoded: the enumeration
  bound actually searched, the variant classes out of scope (SV/CNV/somatic),
  that panel allele frequencies are not the patient population's, and that this
  is not a patient-specific analysis. A reference-only run gets the statement
  that applies to it instead — it read no variant data, so a variant-only
  off-target is not represented — rather than being told about a panel it never
  had.

### Fixed

- **`Site_start` in `observed_haplotypes.tsv` was a coordinate no table row shows.**
  It was `min(start)` over the merge window while the top-1000 tables key a site on
  the highest-CFD alignment's start — differing on **184 of 905 rows** on a real run,
  so a reader joining the companion to `top1000.tsv` on `(Chromosome, Position)`
  silently lost **97 of its 453** variant rows. It is the same defect the per-site
  modal's heading was fixed for in this release; it survived in the FILE because the
  heading takes the clicked row's coordinate and this column did not. Found by an
  independent verification of the shipped bundle against the reference FASTA and the
  population VCFs. (The companion merges a site within the merge window and the tables
  do not, so two table rows can still share one companion cluster — an exact 1:1 join
  was never possible. What is guaranteed now is that the column never names a
  coordinate that appears nowhere, and it prefers a coordinate a table row actually
  SHOWS — the cluster also holds alt-alignment observations that never become rows,
  which is why "its highest-CFD observation" was not enough on its own.) Measured on
  the re-rendered example: **453/453** variant rows of `top1000.tsv` and **440/440**
  of `top1000_crispr_bulge.tsv` now join on `(Chromosome, Position)`, against 356/453
  and 96/440 before.
- **The companion did not cover the CRISPR-Bulge table.** Its own header says it
  "serves the CFD-ranked AND the CRISPR-Bulge-ranked report views", but it was scoped
  to the CFD top-1000 alone: on a real run it covered 453/453 of that table's variant
  sites and only **96 of the CRISPR-Bulge table's 440**, so two thirds of that table's
  `Observed` links had no haplotypes behind them. The scope is the union of both
  tables now, and so is the `--targets` the scored companion is built over — scoring
  only the CFD frame would have left every CRISPR-Bulge-only site with a stated
  absence where a verdict was available. On the example run the companion goes 905 to
  1,675 rows, scored rows 835 to 1,538, and the haplotypes above the operating point
  41 to 111: those 70 were always there and simply had no row.
- **`MAF` is renamed `AF` in the curated table and every download.** It is the
  **alternate**-allele frequency — 7 of the top-1000 rows of a real run exceed 0.5, up
  to 0.93, which a minor-allele frequency cannot do by definition — and
  `observed_haplotypes.tsv` already called the same quantity `AF`, so the two files
  now agree. **This renames a published column**: a script reading `MAF` off a curated
  download will raise rather than silently read the wrong thing. The `--no-maf` flag
  keeps its name. The legend and footnotes say "alternate" and state that the value
  can exceed 0.5.
- **The report never said its headline score is the WORST CASE of two alignments.**
  Every candidate is scored twice — against the reference sequence and against the
  variant sequence — and the `CFD` / `CRISPR-Bulge` column carries the **higher of the
  two**, not the score of the alignment printed beside it. The behaviour is correct,
  deliberate and conservative (a site is reported at its most dangerous reading, so a
  variant that worsens a site cannot be hidden by a low-scoring reference alignment,
  nor the converse), identical for both scorers, and long-standing — but it was
  documented nowhere, so re-scoring the displayed alignment does not reproduce the
  displayed number on the rows where the reference alignment wins. Found by an
  independent verification that re-scored the bundle with the CRISPR-Bulge model and
  a from-scratch CFD implementation: 299 of 300 rows reproduced exactly, and chasing
  the one that did not led here. The rule is now stated in the report's score legend,
  METHODS §8 and the README, each with the measured scale: on a real genome-wide run
  it holds on **182,158 of 182,158 rows**, and the reference alignment is the higher
  one on **340 (0.19%)**. Each alignment's own value was always kept and published —
  `CFD_ref` / `CRISPR-Bulge_ref` in the curated downloads, the `_REF`/`_ALT` pairs in
  `integrated_results.tsv`.
- **The flag under-called a score the row itself shows.** An inconsistency sweep of
  the re-rendered bundle found **15 rows** displaying a CRISPR-Bulge at or above the
  sensitive operating point while `above_threshold` read `unknown` or
  `not-in-scored-companion`. Each verdict was honest about the *scorer* — `unknown` is
  its word for "the frame I harvested carries no CRISPR-Bulge column", and 9 of the 15
  are neighbour sites the companion keeps within 50 bp of a shown site, which the
  scorer's `--targets` cannot cover — and silent about the *haplotype*. Since this
  release tells readers to trust the flag over the score, that is the 2.10.2 blocker's
  failure class in the opposite and worse polarity. Where the scorer cannot speak and
  the row carries a score, the operating point is applied to that score; the threshold
  still comes from `cb_operating_point.py`, the one source the scorer reads, and
  `score_status` records the different provenance as `derived-from-search-score`. A
  `yes`/`no` the scorer did give is never overwritten, so the two cannot disagree on a
  row. After it: **0 rows under-called, 0 over-called**, and all 126 above-point
  haplotypes flagged.
- **`Mismatches`/`Bulges` are the CFD alignment's, and the file now says so.** A row
  reading `Bulges=2` beside a CRISPR-Bulge score looks impossible — the model refuses
  more than one gap column — but the 2 belongs to the *other* alignment, the one those
  two columns describe. Measured on a real run, the CRISPR-Bulge alignment's gap count
  is 0 (526 rows) or 1 (700) and **never 2**, and it differs from the displayed
  `Bulges` on 40% of rows and `Mismatches` on 20%. Both are derivable from the
  CRISPR-Bulge alignment string in the next column, so this is documented in the
  file's header rather than given two more columns.
- **`score_status` said `not-scored` beside a printed score.** One value covered two
  different absences: "no scored companion was built for this run" and "one was built
  and holds no row for this haplotype". On a real run **22 rows** read `not-scored`
  while displaying a CRISPR-Bulge number — true by the value's own definition, since
  the number comes from the search's table and only the scorer's verdict was missing,
  but a status denying a score printed on the same row is the exact contradiction this
  release spent its time removing. The second case now reads
  `not-in-scored-companion`. Anything testing `== "scored"` is unaffected.
- **A variant set kept its LEFTMOST score, not its highest.** The per-site
  companion merged a variant set's alignments by taking the first non-`None`
  score, and observations are sorted by coordinate, while the integrated row
  that links to it keeps the highest-CFD alignment. The two disagreed whenever a
  site's alignments spanned the merge window. On the shipped example report
  `chr8:25178138` showed **CFD 0.7470 in the table and 0.005 in the modal it
  opens** — same variant `rs111245518`, same 39 carriers, a 149x gap, in the
  under-call direction. Worse, within one row of `observed_haplotypes.tsv`:
  `above_threshold` is computed on the BEST alignment, so a real 2.10.2 run
  printed CRISPR-Bulge `2.26e-18` beside `above_threshold=yes`, and a reader
  filtering that file on the score instead of the flag would discard a flagged
  risk. Each score is now maximised independently and the alignment and geometry
  travel with the score they belong to. Re-measured on the example run against
  the same search: **143 of 905 rows had their displayed score corrected**
  (CFD `0.0` to `0.711` on the largest), the row set is identical, and **no
  verdict moved** — the flags were already right; only the number printed beside
  them was wrong.
- **The CRISPR-Bulge table was rendered with the CFD alignment.** The table
  ranked by CRISPR-Bulge took its alignment, mismatches and bulges from the CFD
  projection, beside a score the other aligner produced — an investigator
  ordering primers from that table was reading an alignment that is not the one
  the row was ranked on. It reads its own axis now: on a real genome-wide run the
  alignment changes on **606 of 1000 rows** and `Mismatches` on 251. This also
  resolves, in the data rather than in prose, the rows showing `Bulges=2`
  alongside a CRISPR-Bulge score: **208 to 0**, because the count shown is now
  the scored alignment's, which is never greater than 1. The `CFD` column, the
  coordinate and the strand deliberately stay the CFD axis's — the integrator
  writes no CFD score on the CRISPR-Bulge projection, and the coordinate is the
  site identity the modal and the companion are keyed on — and the caption says
  so rather than leaving it to be assumed.
- **The per-site modal was headed with the wrong coordinate and hid the phase.**
  The heading read the merge window's leftmost member while the link is keyed on
  `Start_coordinate_(highest_CFD)`, so `chr8:25178138` opened a modal headed
  `chr8:25178136` — **55 modals in the shipped report were titled at a
  coordinate no row shows**, which reads as a different site. And `Phase`, which
  the inputs card points a reader at, appeared as a column **zero times**: the
  report asserted a per-haplotype cis phase and showed it nowhere it could be
  checked.
- **The CRISPR-Bulge table excluded on the wrong axis**, so rows whose
  CRISPR-Bulge alignment needs 0 or 1 edits reached a table whose own note says
  those are excluded, showing `Perfect_match = Yes`. Likewise its `Observed`
  cell carried the CFD axis's carrier-gate verdict beside CRISPR-Bulge-axis
  variants — on a real run the two axes name a **different variant set on 16% of
  CRISPR-Bulge-scored rows**, so that cell could say "no haplotype carries them
  together" about variants the row does not show.
- Report text that contradicted the report's own tables: the legend said an
  off-target needing two or more bulges is "never scored or ranked" while
  hundreds of rows showed `Bulges=2` with a score (both true — the scorer nulls
  on more than one gap column, and the `Bulges` column was the other aligner's);
  the inputs card claimed "Every per-sample haplotype is reported with CONFIRMED
  cis phasing" when the code emits four states and a real run gave
  `not-recorded` on 93 of 905; and the summary said perfect matches and dense
  windows are "flagged in the tables", where those columns are blank in all
  2,000 displayed rows because the tables exclude them. Each now says what the
  code does and names the file that has the data.
- The index rows of the rendered page printed the library's **absolute path** — in
  the shipped example report, a maintainer's `/srv/local/...`. The index name
  already identifies the build and the path tells a reader nothing, so it is
  stripped at render time. The bundled `data/indexes_searched.txt` is deliberately
  left byte-identical to the run's own record, which still holds the path: the web
  interface compares that record byte for byte to reuse a job, and a bundle that
  disagreed with the run would be a worse artifact than one carrying a directory
  name.
- **`scripts/haplotype_scores.py` lost the WHOLE file to one over-long variant
  list.** `csv.reader` raises past Python's 131,072-character default rather than
  returning a short row, so a single long field cost every row. On the HPRC
  pangenome panel, with the README's own guide at the default 4/1/1 budget,
  `Variant_info_genome` reaches **190,645 characters**: the report bundled 607
  haplotypes every one of which read `not-scored`, the whole-run companion was
  never written at all, and the job exited 0 with one line on stderr — a report
  whose every risk verdict was blank, and no reason to doubt it. This is not panel
  size: HGDP's 4,091 samples stay under the cap and scored normally on the same
  guide, which is why no HGDP run ever surfaced it. `haplotype_scores.py` was the
  only script reading these tables that never raised the limit; `carrier_roster`,
  `validation_panel` and `extract_flanks` all did. Found by installing 2.10.2 from
  source on a clean machine and running the three documented search paths.
- `extract-flanks` reading a genotype store — because the install ships no VCFs,
  which it announces correctly on three separate lines — then reported the contigs
  no panel covers as being "in none of the **0 VCF(s) read**". On HPRC that was 21
  of 45 contigs, every one an `_alt` scaffold the panel genuinely does not cover:
  the ordinary case the line exists to explain, stated as though no file had been
  opened. It now names the source it actually read.
- `assembly-search` printed a pandas `DtypeWarning` naming seven columns to the
  console at the end of a three-hour job, with the report already written. The
  columns hold mixed types because some sites have no hg38 equivalent — the
  combined table's whole purpose — and the warning was really about per-chunk dtype
  inference. The reader now infers over the whole file: quieter, and the more
  correct of the two readings.
- Docs: the README described `samples_with_a_record_here` as `extract-flanks`'s
  per-window column, in the very sentence meant to stop two numbers being confused.
  `extract-flanks` writes `n_samples`; `samples_with_a_record_here` is
  `carrier_roster`'s name for it. Both names are now given, with which tool writes
  which.
- Docs: `list_vcf.txt` and `list_samplesID.txt` gain a line per index downloaded,
  so the README's copy-paste CLI search — described in its own comment as an HGDP +
  1000 Genomes search — quietly became a **two-panel** search for anyone who
  followed more than one of the Quickstart's four download commands. Supported
  (`--vcf` takes a list), but not what the prose said, as slow as the extra panel
  costs, and its report mixes the panels. Said now at the CLI example, the Docker
  quickstart and the `download` reference, each with the one-line per-panel file
  that searches a single panel.
- `scripts/haplotype_scores.py` enumerated only the NON-best alignments. Both of
  its sources were the altMerge dump and a row filter over it, so a site whose
  only alignment is its best one was in neither, by construction — 83% of the
  ALT-origin sites the report lists on a real 4/1/1 run, dominated by the
  off-targets that exist only on a variant haplotype. It was invisible because a
  missing site produces no row, so the file still looked complete. The sources are
  now read as a union with `integrated_results`, which carries the best
  alignments; observations are deduped across sources and the duplicate count is
  reported. A run with only an integrated table — which a population-level search
  produces — used to refuse outright and now works.
- `pool_index_indels.py` and `pool_search_indels.py` read `sys.argv` and opened a
  multiprocessing `Pool` at import time. Under `spawn` (macOS, Windows) a child
  re-executes the parent module, so it spawned again without bound: 172 GB of
  stderr from two runs, part of filling a machine to zero bytes free. Linux uses
  `fork`, where a child never re-imports, so it was invisible there. The parent
  now publishes one complete configuration instead of holding part of it in a
  local — an asymmetry that had also silently disabled the fake-indel window
  warning.
- `extract-flanks` looked for the genotype store under the run's recorded working
  directory and beside the results folder, but not in the working directory the
  user is standing in — so it refused with "no genotype store under
  Dictionaries/" while `./Dictionaries` sat beside it.

## [2.10.1] - 2026-11-25

CRISPRme 2.10.1 runs on CRISPRitz 2.10.0 and on the indexes of 2.10.0: no index is built again.
HPRC's `Dictionaries` are, for the MNVs' phase, and `download --what indel-genotypes` puts them
into an install of 2.10.0 without the index being downloaded again. The main changes, each told
in its entry below:

- **The MNVs' phase.** An MNV is a record that replaces two or more bases with as many; HPRC v2.1
  has 702,193 of them, and no store 2.10.0 read held one, so a search could list a carrier whose
  haplotype an MNV changes inside the target. Each chromosome's phased store now has an MNV file
  beside its indel file, and the indel post-analysis, the SNP rows, the carrier gate and the
  independent real-data check all read it; three rules say how an MNV and another record that
  overlap on one slot are read. HGDP + 1000 Genomes and the mega hold no MNV, and the release's
  gates moved no row of theirs over seventeen searches, five genome-wide and twelve of chr22; the
  other two of the gates' nineteen are the HPRC searches the fix is meant to move, and it moved
  them: the three classes of wrongly listed carrier fall from 1,163, 558 and 3,334 listings to
  none, and the two genome-wide tables lose 1,345 and 1,133 of their rows.
- **Validation sequences.** `crisprme.py extract-flanks` writes, for each row of a results table,
  the reference flank and one per distinct observed haplotype, with the protospacer+PAM marked in
  each, to order validation oligos from.
- **How the report shows a CRISPR-Bulge score.** The curated tables write six significant digits
  and carry both alignments of a site; the score panels are log10 with the operating point drawn
  on them, and a panel's legends go below it instead of over its points.
- **The off-target numbers.** "95% recall" now says which population it is measured over (the
  threshold is unchanged), both precision-recall figures are redrawn over the whole space they
  claim, the explanation modal and its METHODS document are corrected, and every number that
  appears on more than one surface is held to the one artifact that owns it.
- **Scoring.** A DNA bulge that falls inside the PAM is no longer deleted before CRISPR-Bulge
  scores the site, on either scoring path.

### Added
- **The phased indel genotype store holds the MNVs (the MNVs' phase on HPRC).** An MNV is a
  record that replaces two or more bases with as many (AA>GG). HPRC v2.1 has 702,193 among its
  49.5 million records; HGDP + 1000 Genomes and the mega have none. CRISPRitz cuts a fake-indel
  window for each, so MNV targets are found. But the store kept only the records whose REF and ALT
  lengths differ, so nothing a search read said which haplotype holds an MNV. Each chromosome's
  store (`Dictionaries/indel_genotypes_<vcf>/`) now has an MNV file beside its indel file,
  `gt_mnv_<chrom>.tsv.gz`, in the same format and with the same `.done` marker. It holds one line
  per MNV ALT (REF and ALT of one length above 1) of a record whose FILTER is `PASS` or `.`. A
  carrier's genotype is read as "this ALT or not": a missing allele is not this ALT, and `/` stays
  unphased. On HPRC v2.1 the MNV files hold 699,719 lines and 11,655,450 carrier entries, 19.3 MB
  gzipped, beside 604 MB of indel files (METHODS section 4, MNVs in the phased store).
  - `build_indel_genotypes` writes both files in one pass over the VCF, each only where it is
    missing or not current. A store of 2.10.0 thus gains its MNV files and keeps its indel files
    byte for byte, and a VCF with no MNV gets an MNV file of no record.
  - `build-index-only` (its STEP 1c) writes, for each chromosome, whichever file of the store is
    missing or not current, a job per chromosome. The store's unfinished mark and the check for a
    partial store cover both files, and after a worker dies the jobs run again ask only for the
    files still not current. A build of 2.10.0 run again with 2.10.1 gains the MNV files, keeps
    its indel files and their markers byte for byte, and says how many chromosomes got their MNV
    file alone.
  - A search that enriches a dataset itself does the same (`search_indel_snp.py store`).
  - `build_indel_genotypes.py --mnv-only <vcf> <store folder> [<samplesID>]` adds the MNV file of
    the VCF's chromosome to a store and leaves its other files as they are. A samplesID file or a
    store folder that is named but not found is an error.
  - CRISPRme 2.10.0 opens the indel file by name, so it reads the same rows from a store that has
    the MNV file.
- **`publish-index --stage-only <folder>`.** It packs into `<folder>/indexes/` what the publish
  would upload (the index's archive, each companion it would upload and that companion's record)
  and writes `<folder>/staged.sha256`, the SHA-256 of each archive. It uploads nothing: it asks
  for no token and makes no upload client, and its only calls to the Hub are the anonymous reads
  of the companions' records that a publish makes, to keep a companion the repo holds already and
  to refuse another build unless `--replace-companions`. It refuses a folder that holds a staged
  publish already. It prints, and does not run, the commands that publish the folder in one Hub
  commit with `indexes/SHA256SUMS`: the repo's head, `scripts/hf_sha256sums.py --staged`, one
  `scripts/hf_one_commit.py` of the folder, then the check that the Hub holds what was staged.
  `scripts/hf_one_commit.py` (new) calls `HfApi.create_commit`, which sends one commit request
  for every file at once and does not retry it, with the head as `--parent` so a repo that
  moved in between is refused rather than overwritten; `hf upload` of a folder is **not** used,
  because `upload_folder` commits each batch as the batch closes (250 operations, 100 MiB of
  regular content, or 300 s of age), so a folder whose first file is 29.55 GB can land as two or
  three commits and a download in between meets a new companion beside the old archive.
  `publish-index` itself makes one commit per file. HPRC's republish uses it (Changed).
- **`download --what indel-genotypes --dataset <panel>`: the MNVs for an install of 2.10.0.**
  `crisprme.py download --what indel-genotypes --dataset hg38_HPRC` fetches the panel's
  `indel_genotypes_hg38_HPRC` companion (0.61 GB), which holds the MNV files, and installs it whole
  in place of the store, where it is the documented upgrade: each indel file and marker the one
  installed, byte for byte, and a whole MNV file for each chromosome. Anything else is refused and
  nothing installed (`DownloadIntegrityError`): an archive whose files are not what its record
  says, indel files that differ from those installed, a chromosome left without its MNV file.
  Where the repo's companion holds no MNV file yet (2.10.0's), it says so and installs nothing. A
  store with every MNV file, whole, costs no call to the Hub; one with a corrupt MNV file is
  fetched again. It writes the companion's marker, `Dictionaries/.indel_genotypes_<panel>.json`. A
  search of 2.10.1 then reads the MNVs' phase on that install, without the index being downloaded
  again (about 32 GB). The NOTE of a store without the MNV files names the command, as do
  `download --help` and `docs/TROUBLESHOOTING.md` §15.
- **`crisprme.py extract-flanks`: the genomic sequence around an off-target, per observed
  haplotype, to order validation oligos from.** A shortlist says where a site is;
  validating one in the lab needs what is there. For a site in a variant region that is
  not one sequence: the reference has one, each distinct haplotype observed in the panel
  the search read has another, and the haplotype that carries the variant MAKING the
  off-target is usually not the reference one, so primers designed off the reference can
  measure the wrong locus. Given a results table (the report's top-N download or an
  `integrated_results.tsv`), the command writes, per row, the reference flank and one
  flank per distinct observed haplotype -- deduplicated by sequence, each with the samples
  and, where the VCF is phased, the haplotype side that carries it; `--max-haplotypes`
  caps how many are written, 10 by default and every one at `--max-haplotypes 0`, with
  `n_haplotypes` always the row's true total -- as a FASTA plus a
  TSV index that joins back by the input's line number and rank. The protospacer+PAM's
  offset and length are marked inside every flank, read from that haplotype's own
  coordinates, so an indel that shifts the site reads as a shifted offset rather than as a
  miscount, and a `target_found` column says whether the haplotype reads the row's
  protospacer at all. The window is cut on the reference, so every haplotype of a site
  covers one genomic interval and an indel inside it shows as a longer or shorter
  `flank_len`. It never invents a haplotype: an
  unphased heterozygous call, a missing allele, a slot whose records describe the same
  bases twice, two genotyped VCFs that share a sample, a target near a contig end and an
  input the run's records name but that is gone are each reported or refused BY NAME. With
  `--results` the reference, the VCFs and the samples list come from the run's own
  sidecars. `--anonymise` writes no sample identity anywhere (FASTA names never carry one);
  `--max-haplotypes` (default 10) keeps the output readable without hiding anything -- the
  haplotypes that hold the off-target come first, `n_haplotypes` always gives the true
  total and the notes count what was left out. What each column may CLAIM is held to what
  was read: the reference entry says `no-vcf-covers-this-contig` where VCFs were read but
  none holds the contig (chrY, `_alt`, `_random`, `chrUn` under a typical panel: 46 contigs
  and 54 rows of one real 1,000-row shortlist), `reference-only` where no VCF was read at
  all and `no-genotyped-vcf-for-this-contig` for a sites-only dataset, rather than claiming
  every sample reads as the reference there, and the contigs
  nobody was read for are named once in the log; `n_samples` is the UNION of the samples
  written and those unresolved, so a sample with one copy written and one unresolvable is
  counted once (two rows of a real run printed more samples than the panel has); a slot
  whose records overlap is set aside only where the overlap meets the target's own span,
  so a clash elsewhere in the window no longer costs the row its protospacer and shifts
  every coordinate it prints; `--include-filtered` marks what it writes (the note becomes
  `filtered-records-written:N` and each non-PASS record carries its `FILTER` in the
  `variants` column), so no low-quality base reaches an oligo unmarked; and the `guide`
  column is filled for the report's curated download, which names the guide
  `Aligned_spacer+PAM` (the alignment's gap taken out, so the column is the same guide on
  every line and several guides' files merge on it). Index the VCFs (`tabix -p vcf`)
  first -- without a `.tbi` each is read end to end once to find its contigs, which is
  minutes per panel-sized file before the first flank is written: the README says so.
  THE WINDOW IS ANCHORED AND PARAMETRIC, so one command serves a 32-mer oligo assay and
  an amplicon design without an edit to it: it is the target plus a padding at each of its
  two ends, each named for what it sits beside, in the GUIDE's orientation --
  `--upstream N` beyond the protospacer (default 3), `--downstream M` beyond the PAM
  (default 6), a 32-mer for a 20-nt spacer with a 3-nt PAM, with the protospacer+PAM at
  `target_offset 3`. The anchored form is the default because it is the general one (its
  meaning does not depend on the target's length) and because a short oligo read straight
  off the site has no primer slack to absorb a padding error; the symmetric form is
  `--window W`, which IS `--upstream W --downstream W` (giving both forms in ONE PLACE --
  both on the command line, or both in one preset section -- is refused, not resolved),
  and `--preset amplicon` is 200 beyond each end. A `--preset` is a NAME for a set of
  these flags, read from `PostProcess/flank_presets.conf`, `$CRISPRME_FLANK_PRESETS` and
  `--preset-file`, listed by `--help`, and always beaten by a flag on the command line
  -- including by the other FORM of the window, since a preset's `window = 200` is 200
  beyond each end, so `--preset my-assay --window 200` is 200 at both ends and
  `--preset amplicon --upstream 5` replaces that one end: an assay with its own
  geometry is a line of configuration, not a change to CRISPRme.
  STRAND AND PAM SIDE ARE READ, NEVER ASSUMED: on a minus-strand row the bases beyond
  the PAM are at the genomic left, and on a 5' PAM (Cas12a TTTV, PAM then protospacer)
  the target's two ends swap, so the same two numbers land on the OPPOSITE genomic
  sides -- taken from the PAM file the run's own command line names (whose signed
  length carries the side), else its `Params.txt` `Pam` with the side read off the
  table's `Aligned_spacer+PAM` run of N's, else `--pam-file` / `--pam-motif
  --pam-side`; where none of them answers and the two paddings differ, the command
  refuses rather than guess SpCas9. Sequences are written as the GUIDE reads them by
  default, `--orientation genome` writes the reference's plus strand instead, and
  `orientation` and `emitted_strand` are on every line with the coordinates genomic
  either way. BULGES ARE HANDLED EXPLICITLY, not assumed away: a 32-mer assumes
  protospacer+PAM is 23 genomic bases, which fails wherever the alignment carries a
  bulge (a DNA bulge is one genomic base more, an RNA bulge one less -- and
  bulge-carrying sites are the class CRISPR-Bulge under-detects, so they are
  over-represented in any sensitive-threshold fill-in). The default keeps the paddings
  and lets the total vary, which keeps the sequence genomically true;
  `--length-policy fixed-total` holds the reference interval at
  upstream+spacer+PAM+downstream and takes the difference out of the padding (beyond
  the PAM first, never below zero). Either way the row says its own: `flank_len`,
  `target_span_ref`, `nominal_target_len`, `bulge_type`, `pad_upstream`/`pad_downstream`
  as applied, `window_spec`, `pam_side`, `length_policy`, and the greppable notes
  `target-span-not-nominal:<span>/<nominal>` and
  `padding-moved-to-hold-the-total:<+-n>`. `--annotate-table` writes the INPUT TABLE
  back out with the sequences added as columns -- `flank_ref`, `flank_alt` (the primary
  ALT: the one that HOLDS the off-target, most carried first), `flank_alt_count` (how
  many DISTINCT ALT sequences the row has, the true total whatever `--max-haplotypes`
  wrote), the length and the target's offset and length inside each, and
  `flank_row_id` to join -- on the report's top-N download and on an
  `integrated_results.tsv` alike. A row with several distinct ALTs keeps them in the
  companion FASTA/TSV -- the ten most carried that hold the off-target by default (an
  order that reads no score, so the cap can drop a higher-scoring haplotype before a
  lower-scoring one) and EVERY one at
  `--max-haplotypes 0`, that cap applying to those two files and not only to the cell,
  with `flank_alt_count` always the true total and `flank_notes` counting what was left
  out (on the 1,000-row shortlist above it binds on 11 rows at the 32-mer). None is
  crammed into a cell unless `--alt-list` asks -- and that cell is POSITIONAL, element
  k being `hapK` and the first element `flank_alt`. A haplotype that DELETES the whole window (one of
  the 4,017 entries the 32-mer wrote on that shortlist -- entries, not the 3,069 distinct ALT
  sequences counted below; none of the 10,354 at `--window 200`) holds
  no bases at all there: it keeps its TSV line with `flank_len 0`, its carriers and the
  note `window-deleted-on-this-haplotype`, writes NO FASTA record (a header with no
  bases shifts every record after it for a reader pairing them by position) with a
  blank `fasta_id`, and takes the placeholder `(window-deleted)` in the list cell and
  in `flank_alt`, so an empty `flank_alt` keeps its one meaning: no ALT entry at all.
  The input table is read as plain tab-separated text, ONE ROW PER PHYSICAL LINE -- a
  double quote in a cell is a double quote -- and `--annotate-table` refuses to write
  anything if its own count of the data lines ever differs from the reader's, because
  one row's sequence on another row's line looks exactly like a right answer.
  `--filter` selects rows by an expression over the TABLE'S
  OWN columns (a name Python cannot hold is written with underscores, `CRISPR-Bulge` as
  `CRISPR_Bulge`, or as `col("...")`), with the CRISPR-Bulge sensitive operating point
  available BY NAME as `CB_SENSITIVE` from `cb_operating_point` rather than copied as a
  number, so a filter written today still means "the sensitive threshold" after a
  re-fit: both alignments above it is
  `--filter 'CRISPR_Bulge >= CB_SENSITIVE and CRISPR_Bulge_ref >= CB_SENSITIVE'`. A row
  is kept when the expression is true AND every cell it read AS A NUMBER had one -- a
  missing cell is not zero, and a negated test would otherwise select exactly the rows
  nobody measured; `has("col")` asks about presence without reading the value, and the
  count of such rows is printed. Compared with a STRING a cell is its own text, because
  the same characters are data in another column: `Strand == "-"` selects the
  minus-strand rows and `Gene_region == "-"` the intergenic ones, while `-` in a score
  column is still missing. A row the filter dropped still keeps its line in the
  annotated table (`flank_notes filtered-out`) unless
  `--filter-drop`. THE WINDOW DOMINATES HOW MANY ALT SEQUENCES A SITE HAS, which is what
  an assay sizes its extra targets from, so every such figure is labelled with the
  window it belongs to: on the 1,000-site shortlist of a genome-wide HGDP+1000G run
  (4,091 samples), `--window 200` gave 940 of 1,000 sites with at least one ALT flank
  distinct from the reference and 939 with MORE THAN ONE (median 22 per site, max
  4,263, 10,354 sequences), while the 32-mer default gave 803 and 546 (median 2, max
  837, 3,069 sequences) -- fewer, but still more than half the sites with more than one
  distinct ALT 32-mer, so a plan that assumes one ALT sequence per site is wrong on
  about half of them at either window.
  Haplotypes are written by the SAME code the
  independent indel-row check is built on, now in `scripts/variant_haplotypes.py` (the VCF,
  reference and haplotype readers) and `scripts/run_records.py` (a run's own sidecars),
  both moved whole out of `scripts/check_indel_rows.py` and both standard library only:
  two readers of one VCF that disagreed would be two answers to "what does this individual
  hold here?", and one of them would send a user's oligos to the wrong sequence. The
  checker's behaviour is unchanged (its full suite passes, and it still runs standalone and
  imports no CRISPRme module). README section 2.2.12, METHODS section 7.1,
  `docs/offtarget_risk_summary_METHODS.md` section 3.6, and a new CI suite
  (`PostProcess/test_extract_flanks.py`, 162 tests) with a mutant for every rule.

### Changed
- **HPRC's Dictionaries are published again, with the MNV files**, on 2026-11-24, in one Hub
  commit (`1a3593e8`, above its pinned parent `a4d4bc00`: 6 files, 32,620,221,147 bytes). Only
  `Dictionaries/indel_genotypes_hg38_HPRC/` changes: it gains 24 `gt_mnv_<chrom>.tsv.gz` and their
  markers (about 19.3 MB). Its indel files, the registry, the indel logs, the genotype store, the
  index and its INDELS index stay byte for byte. `dictionaries-bundle_hg38_HPRC` and
  `indel_genotypes_hg38_HPRC` are packed again. So is `20-NRR_3_hg38+hg38_HPRC` (29.55 GB): its
  index files are the same, but its manifest names the bundle by its fingerprint, and a download
  refuses a bundle the manifest does not name. `genotypes_hg38_HPRC` stays as it is (the same
  fingerprint). The three archives, the two companions' records and `indexes/SHA256SUMS` went up
  in that one commit (`publish-index --replace-companions --stage-only`, then the commands it prints:
  `scripts/hf_one_commit.py`, one `HfApi.create_commit` request pinned to the head it was staged
  against, not `hf upload`, which can split a folder this size into two or three commits).
  No index name, index format or catalog entry changes. Each archive's size, SHA-256 and that Hub
  commit are in `docs/INDEX_PROVENANCE.md`, in a section of its own. 2.10.0's stay in the Hub's
  history. CRISPRme 2.10.0 reads no MNV file, so it gives the same rows on the new archives —
  measured, not assumed: a clean-room install of the released v2.10.0 image, running only its own
  code, installed from these archives with no `DownloadIntegrityError` and reproduced its
  pre-republish table byte for byte. A download of HPRC in flight at that commit can fail once,
  and works when run again (`docs/TROUBLESHOOTING.md` §15).
- **The real-data checker reads the MNVs as the search does** (`scripts/check_indel_rows.py`). A
  run of 2.10.1 says in its `log_verbose.txt`, for each chromosome whose indel log lists an MNV,
  whether it read the MNVs from the store's MNV file (Fixed). The check takes its model from those
  NOTEs, by dataset and chromosome, and refuses a log that says both of one chromosome (exit 2).
  Where the run read no MNV file, it reads the run as 2.10.0's: a carrier listed through an MNV
  that changes the target is a documented limit (`limit-indel-row-mnv`, `limit-snp-row-mnv`,
  non-gating). Where the run read one, an MNV is a second record of the slot, read by the rules of
  the Fixed entry, and an MNV row's carriers are read by their phase. Such a listing then gates:
  `indel-row-mnv-carrier` on an indel row, and `snp-row-mnv-carrier` on a SNP row, the one class
  of the otherwise report-only SNP-row report that gates. The three shapes the decomposition
  leaves (Fixed) are read as the rules have them and checked like any other reading, so a run that
  **lists** a carrier one of those readings takes off a row fails the check; the other direction,
  a run that does not list a carrier a reading keeps, raises nothing that gates (its target is
  counted, never demanded). The two classes
  that counted them apart while the readings were open, `open-complex-in-deleted` and
  `open-snp-row-snv-mnv`, are gone. On a slot of
  rule (c) the check reads the rows as the indel post-analysis does, and its findings there state
  the carrier gate's own convention. A target that needs an MNV and another indel-path record stays
  the two-indel limit (`limit-two-indels`). On the README guide's genome-wide searches of HPRC v2.1
  run without the MNV store, per sample and population-level, the check gives the same findings in
  soundness as before, byte for byte (7,860 and 3,873, none gating). Its two worker pools now fork
  after `gc.freeze()`, so that a worker does not copy the objects it shares with the parent process
  when it reads them: on the population-level search, the pool's summed private memory went from
  7.43 to 2.92 GiB, with the same findings. The run's peak, while it reads the tables, is the same
  (about 106 GiB on the per-sample search).
- **The report's curated tables write a CRISPR-Bulge score with 6 significant digits, not 4
  decimals.** The in-report top-1000 table and every download (`top1000.tsv`,
  `top1000_crispr_bulge.tsv`, `panel_top100.tsv`, the per-tier TSVs) printed the score with
  `"{:.4f}"`, whose floor is 5e-5: the sensitive operating point, 1.9e-4 at the default
  95% recall, printed `0.0002` and so did every score from 1.5e-4 to 2.5e-4, on either side of
  it, while everything below 5e-5 — nearly every row of a top 1,000 ranked BY CRISPR-Bulge —
  printed `0.0000`. A reader could not tell from the column which side of the threshold a site
  was on. The cells now carry `cb_operating_point.score_text`, `"{:.6g}"`: the same text the
  post-analyses have written into the search's own tables since 2.8.0 (`cbulge_rows`,
  `targets_scoring`), so the report re-formats the value it reads rather than rounding it a
  second time, and the format lives beside the threshold it has to make readable. Six
  SIGNIFICANT digits keep a plain decimal where one is legible (`0.00019`) and turn to
  scientific notation only below 1e-4 (`2.35e-39`), and are inside the precision of the model's
  float32 output (~7 digits), so no digit printed is noise. A row the model does not score
  keeps its `-`, and a true zero reads `0`. **CFD is unchanged, at 4 decimals**: it is
  calibrated, uses the whole 0-1 range, and its thresholds (0.05 / 0.2 / 0.5) are far from any
  display floor. **The search's result tables are not touched.**
- **The report's curated tables carry both alignments of a site.** They had one protospacer
  column, `Aligned_protospacer+PAM`, which holds the variant (ALT) sequence and falls back to
  the reference one on a row no variant creates — so the table never showed what the variant
  changed, and a collaborator designing a validation assay had to go back to the raw results
  for the reference sequence. A column of its own, `Aligned_protospacer+PAM_REF`, now sits
  between `Aligned_spacer+PAM` and it, so the three read top to bottom as the alignment of the
  site. The other column is unchanged, fallback included. A variant-created site that is absent
  from the reference has no reference alignment and shows `-` there; a run with no variant
  off-target (a reference-only search, an `assembly-search` combined report) drops the new
  column instead of repeating the other one on every row, as it drops `Observed`. The in-report
  table shows all three in a monospace cell, so their columns line up.
- **The report's CRISPR-Bulge score panels are log10, with the operating point drawn on them.**
  Panels (c) and (d) of Section 2, and the results page's and Personal Risk Card's top plots
  (`CRISPRme_plots.py`, `CRISPRme_plots_personal.py`), drew this score on a linear 0-1 y-axis:
  with the sensitive operating point at 1.9e-4 and a genome-wide run's sites orders of magnitude
  below it, every point lay on the bottom rule and the threshold could not be drawn at all. The
  axis is now log10, with that operating point (from `cb_operating_point`, never a number
  written in the plot) as a labelled dashed line. A log axis cannot show 0 and the model's
  float32 output underflows to exactly 0 for a few percent of the rows of a genome-wide run: a
  floor is set one full decade below the smallest non-zero score the panel has to show, the
  zeros are drawn ON it inside a shaded band that the legend and the caption name as "0", and
  the axis always reaches down far enough for the threshold line — so no point is dropped and
  none is mistaken for a real small score. A panel whose own sites all scored above 0 — a
  top-N ranked BY the score, typically — has no such band, and its caption says so instead of
  promising one. The -1 the pipeline writes for a row it does not
  score is not a zero and is drawn nowhere, as it fell outside the 0-1 window before. The
  ref->alt arrows are drawn from one data point to the other (the old +0.02/-0.04 trims were
  lengths of a 0-1 axis), the allele-frequency sizing and the perfect-match stars are unchanged,
  and a panel with no valid score still raises for its labelled placeholder. **CFD's panels keep
  the linear 0-1 axis**, and the search's result tables are not touched.
- **A score panel's legends go below the panel, not on top of its points.** Both boxes — the
  allele-frequency size key and the colours — sat inside the axes, at "upper center" and "upper
  right". On the linear 0-1 CFD axis that was survivable, because a top-1000 CFD curve falls away
  from the top-right corner; on the CRISPR-Bulge log10 axis it is the opposite, since the axis
  reaches down tens of decades to the zero floor and so presses every well-scoring site into the
  top band of the panel, right under the two boxes — and the threshold and "= 0" entries the log
  axis adds had made the colour box taller still. On a real genome-wide run's top 1000 (axis
  1e-31 to 1) the colour box alone covered 1,481 of the 2,000 drawn points, scores 1.5e-9 to
  1.1e-3, i.e. the whole neighbourhood of the sensitive operating point the panel exists to show;
  both boxes together covered 79% of the points. They are now drawn in one row BELOW the axes —
  size key left, colours right — by `cb_operating_point.legend_below`, which every panel of all
  three drawing paths (the report's Section-2 panels, `CRISPRme_plots.py`,
  `CRISPRme_plots_personal.py`) calls, so they cannot drift apart. Below rather than beside: the
  panels are wide and short and the Personal Risk Card prints two side by side, so a right-hand
  column cost 32% of the data area's width against ~0.4 in of height for a row underneath. Every
  entry and its wording are unchanged, and the data area keeps the size it had — the figure grows
  by the height of the row (8.0x3.2 to 8.0x3.57 in; 7.5x2.25 to 7.5x2.62 in) instead of the axes
  shrinking to pay for it. The plot scripts now save with `bbox_inches="tight"` so a legend
  outside the axes is not cut off, and the size key is no longer clipped to the axes box, which
  kept it out of the saved area.
- **The Docker image keeps no conda or pip package cache.** The Dockerfile's `micromamba clean
  --all --yes`, at the end of each RUN that installs an environment, removes the cached packages
  no environment uses, but keeps the folder of every package one uses, and in it each file the
  environment holds a copy of rather than a link to. 2.10.0's amd64 image carried 1.35 GB of such
  files in `/opt/conda/pkgs` (8,019 files, linked into no environment; 1.19 GB of them of the
  scorer environment's own packages, the TensorFlow library alone 1.06 GB), and its arm64 image,
  whose TensorFlow is the PyPI wheel, 308 MB of pip's cache in `/root/.cache/pip`. Each of the two
  RUNs now removes the whole cache (`--force-pkgs-dirs`), and pip writes none
  (`PIP_NO_CACHE_DIR`), so that no layer keeps them. Nothing reads the cache at run time: with it
  pointed at a folder that does not exist, the published 2.10.0 image's `micromamba run`,
  `scorer-env check` (its compute self-test included) and the searches of the SNP and indel
  oracle, CFD and CRISPR-Bulge scored, ran as with it; a later `scorer-env create` or `update`
  downloads what it needs, as it did. The docs' sizes of the image are 2.10.0's until the release
  measures its own (`docs/RELEASE_CHECKLIST.md`, D).
- **The report generator's version is 2.5** (`REPORT_GENERATOR_VERSION`, which the report's
  footer prints). It had been 2.4 since CRISPRme+ 2.4.0, through the generator's changes of
  2.10.0. The website's example report, rebuilt here from the same search (Fixed, below),
  prints it: its footer said "report generator v2.4" and now says v2.5.
- **A search lists the reference genome's chromosomes without a `basename` process per FASTA
  file** (PR 107, Tim Barry). `submit_job_automated_new_multiple_vcfs.sh` named each chromosome
  after its file with `$(basename $file_chr)`, once per variant dataset of a search: on hg38 with
  its alternative contigs (455 files) that took 0.96 s in the 2.10.0 image, and now, with
  `${file_chr##*/}`, 0.008 s. Every name of letters, digits, `_`, `.` and `-` in a folder whose
  path holds no space lists as before (hg38's 455 byte for byte, in the image's bash and the
  host's). The old form, its path unquoted, also split a path holding a space, and expanded a
  name that is a pattern matching another file's (`chr[8].fa` beside `chr8.fa` listed `chr8`
  twice); those now list as named.
  PR 107's other fix, the package specs after the channels in `scorer-env create`'s command, was
  made the same way in 2.8.1.
- **"95% recall" now says which population it is measured over, and every document gives the
  deployment-matched figure beside it. The threshold itself is unchanged.** The sensitive
  operating point is a quantile of the held-out benchmark's 287 validated positives — and 40 of
  those 287 are each guide's own **on-target**, perfect 0-mismatch matches, while the ranked list
  a reader acts on excludes perfect matches. So the published 95.12% is recall over a population
  the deployed ranking does not contain. Re-measured on the same benchmark: over off-targets only
  (247 positives) `CB ≥ 1.9e-4` recovers 233 of 247, **94.33%** (guide-cluster 95% CI [0.902,
  0.994]), and under the best-CRISPR-Bulge alignment the report's own tables are ranked by, 241 of
  247, **97.57%**. The value **stays at 1.9e-4**: recomputing the quantile on off-targets only
  moves it to 3.8e-5 (5.1× lower) on the assay's alignment but to 1.1e-3 (5.7× higher) under the
  best-alignment view, and higher again weighting each guide equally, so the correction has no
  determinate sign; the two candidate points lie inside each other's bootstrap intervals (p =
  0.375 / 0.447), 0.705 decades apart in an interval 2.72 decades wide; the 40 on-targets buy
  **two** permitted misses at the 95% target, not forty (`ceil(0.95×287) = 273` permits 14,
  `ceil(0.95×247) = 235` permits 12); and the 99%-recall point, 1.5e-8, is the *same number* on
  both populations, so the question does not reach that target at all. Dropping the on-targets is
  also not the noisier estimate it was described as: the off-target-only 95% interval is narrower
  than the published one, and re-running the bootstrap over the full 40-guide frame (15 guides
  contribute no off-target positive) returns a bitwise identical interval.
  `PostProcess/cb_operating_point.py`'s docstring, `docs/offtarget_risk_summary_METHODS.md` §3.5,
  `METHODS.md` §8 and the README feature list now all carry the population with the number.

### Fixed
- **Where the phased store holds the MNVs, a search reads them by their phase.** Up to 2.10.0 an
  indel row listed a carrier whose haplotype also holds an MNV inside the target, and a SNP row did
  the same. An MNV row's carriers were the indel log's, their phase unknown (PUTATIVE). In the
  README guide's genome-wide search on HPRC, 2.10.0's release gate counted 1,163 such indel-row
  listings at 94 sites per sample (558 at 73 sites population-level) and 3,334 SNP-row listings at
  219 sites: the limit METHODS sections 4, 8 and 10 document. With a store that has its MNV file
  (Added):
  - the indel post-analysis, in either analysis mode, reads an MNV as one more record of the
    store. An MNV row's carriers are read by their phase, each slot resolved with its own SNP
    alleles and second records. An MNV on the slot of another record's row is read on the slot's
    bases, as a second indel is, so a slot whose target bases the MNV changes leaves that row;
  - a per-sample SNP row's carrier whose haplotype holds an MNV inside the target leaves the row
    (population-level SNP rows are unchanged);
  - the carrier gate finds an MNV a row names in the panel and tiers it on the phased haplotypes
    (2.10.0 read it as "not in the panel"). An MNV inside a SNP-only row's target takes a
    haplotype holding it out of the combination; the state keeps its label, "indel in the
    target".

  Two helpers read an MNV as an indel up to 2.10.0. `indel_snp_cis.local_haplotype` wrote an MNV's
  bases after the base before it, so a slot with an MNV on a target's first base in a repeat read
  as holding the target. `indel_snp_cis.changes_span` counted an MNV's ALT as inserted bases. Both
  now read its bases in the places of those they replace. The fixes touch only the records whose
  REF and ALT have one length, which no store of 2.10.0 holds.

  An MNV and an indel whose REFs share a base on one phased slot (33,739 pairs on HPRC v2.1,
  245,045 slots) are read by three rules the PI confirmed (2026-11-20; a fourth reading,
  confirmed with them, is below). METHODS section 4 gives each shape of such a pair on both
  records' rows:
  - (a) an MNV only on bases the window's deletion deletes changes nothing, as METHODS section 4
    reads any variant there;
  - (b) a deletion on bases an MNV replaces is read as the deletion's haplotype: an MNV window
    loses no base, so the slot leaves the MNV's rows;
  - (c) an MNV and an indel at one POS are other alleles of that position, a phasing artefact:
    each is read without the other, on both records' rows, where the chromosome's MNV file was
    read.

  The carrier gate keeps its 2.10.0 convention at one POS: another allele at the position of a
  variant the row names makes the slot one of unknown phase (`phase not known`), where the indel
  post-analysis lists the carrier by its phase.

  **Three more shapes, decided on the measured evidence (2026-11-22).** They are artefacts of
  turning the pangenome graph into VCF records: `vcfwave` cuts each bubble into pieces, HPRC's
  merge joins pieces of different bubbles at one POS, and CRISPRme's own `bcftools norm -m -any -f
  hg38` left-aligns each indel against hg38 alone, so in a repeat it slides across the haplotype's
  other variants. Each reading was measured against HPRC's pre-vcfwave original records (the raw
  `vg deconstruct` VCF read with `vcfbub`'s rule) over all 921 slots, 16 of the recovered
  haplotypes confirmed character for character against the carriers' release-2 assemblies. "Real"
  there means the 23-mer occurs somewhere in the carrier's true sequence over the window, so every
  false count is a lower bound and every share of real an upper bound.
  - **A complex record wholly inside the bases a deletion deletes** (31 pairs, 249 slots): the
    slot leaves both records' rows and is listed nowhere, as up to 2.10.0 — no code change. The
    reading the PI had confirmed on 2026-11-20, that it changes nothing, was withdrawn when
    measured: it lists 4,864 23-mers of which 692 are false, and outside the chr1:977,063 VNTR it
    is 676 real against 692 false.
  - **An SNV and an MNV on one slot** (28 pairs, 150 slots): read base by base. The MNV's bases
    stand where it replaces them, and on a base it keeps the SNV's base wins — the originals
    decide 16 of the 20 slots where the two differ and name the SNV's base in all 16 (chr6 ×14,
    chr9, chr19; two of them confirmed against assemblies). An SNV whose base is neither the MNV's
    base there nor the reference base it keeps is a true third-base conflict, one slot of HPRC
    v2.1 (chrY, one copy, the records' CONFLICT field naming another sample), and that slot leaves
    both records' rows. Read so, with that slot listed nowhere, the rule lists 81 false 23-mers of
    12,371, where reading each record without the other lists 5,106 of 20,677 (the measurement's
    base-by-base column reads the conflict slot as the SNV alone and counts 106 of 12,396; its 25
    listings there are every one false). The indel rows, the SNP rows and the carrier gate
    read it the same way, the gate away from the position of a variant the row names, where its
    own convention (a rival allele of that position) comes first, as since 2.10.0.
  - **An indel at the POS of a complex record**, one of the two keeping no anchor base (50 pairs,
    522 slots): the slot is read with the complex record alone, 84.8 % real (98.0 % for the
    insertions), catching 90.4 % of the real targets, where reading each record without the other
    is 48.5 % real with 12,009 false 23-mers and the indel alone is 23.4 % real. The deletions
    were already read so; the 35 insertion pairs move, their slots having left both rows. 79 % of
    the false listings left come from one locus, chr1:108,452,980, where no reading is right.
    A pair whose records both keep an anchor base, and one whose records keep none, are unchanged.

  Not making the collision — splitting and trimming without left-aligning — belongs to the next
  HPRC rebuild, not to 2.10.1.

  A store without the MNV file (2.10.0's, and 2.8.1's HPRC v2.0 archives) is read as 2.10.0 read
  it. The run's `log_verbose.txt` says so once for each chromosome whose indel log lists an MNV,
  with how to add the file (`build-index-only` of 2.10.1, or `download --what indel-genotypes` for
  an index downloaded from Hugging Face, Added); a run that read one says that too. An MNV file
  that cannot be read to its end (corrupt, cut short) costs the MNVs alone: the indel
  post-analysis, the SNP rows and the carrier gate read that chromosome as with a store of 2.10.0,
  its indel file as it is, and each says so in a NOTE that says how to write the file again; the
  gate does not stop on it. The release's gates measured all this, over the nineteen searches of
  2.10.0's own real-data gate that ran: two of them genome-wide on HPRC, where the fix is meant to
  move rows, and seventeen on panels that hold no MNV, where it must move none. On HPRC v2.1 the
  two gating classes the check raises for a carrier an MNV takes off a row count 0:
  `indel-row-mnv-carrier` per sample and population-level, and
  `snp-row-mnv-carrier` per sample (a population-level run's SNP rows are a worst-case union, and
  the check counts no SNP-row class on one). `limit-putative-carrier`, raised where the check had
  to guess a carrier's phase, falls from 6,105 per sample and 3,414 population-level to 0, and the
  per-sample run's `carrier-missing`, `limit-snp-row-unphased` and `limit-two-indels` are
  untouched. HGDP + 1000 Genomes and the mega hold no MNV, and no row of theirs moved in any of
  those seventeen: five genome-wide searches wrote every BED, TSV, PNG, `bestMerge.txt` and
  integrated-results table with the md5 it had without the MNV work, and twelve further searches
  of chr22 -- SpCas9 NRG in both analysis modes, the mega beside HGDP + 1000 Genomes, Cas12a's
  5-prime PAMs, SaCas9 at 21 and 22 nt, the PAM-less index and the TRAC guide -- moved no row
  either.

  Two limits stay. A target held only through an MNV and another indel or
  MNV is still not generated (a fake-indel window holds one record), so the fix moves such a
  carrier from a wrong row to none. And a target held only through two indels stays unreported, as
  in 2.10.0. Covered by `test_mnv_overlap_rules` (the three shapes above, on the real records,
  each against a mutant of the shipped code), `test_indel_genotypes`, `test_indel_snp_cis`,
  `test_indel_haplotype_resolution`, `test_indel_overlaid_rows`, `test_snp_row_indel_carriers`,
  `test_haplotype_prioritizer`, `test_search_indel_snp`, `test_build_index_only_atomic` and
  `test_panel_companions`, and by four MNV sites of the SNP+indel oracle (`test/indel_snp_oracle`,
  which validate-benchmarks runs through the real CLI): an MNV on a target's first bases in a
  tandem repeat, an MNV row resolved by phase, an MNV at a deletion's POS (rule (c)) and an MNV in a
  SNP row's target.
- **The website's example report is this release's report, not the one the defective figures
  shipped in.** `docs/example-report.html`, which the website links ("See an example report"),
  is generated: it still carried the PRE-FIX precision-recall PNGs and the prose the
  explanation corrections replaced -- an AUPR row headed "held-out" over a CFD column that
  holds nothing out, 359 positives printed as "sites", "bulge=1 AP ~ 0.01, essentially the
  prevalence floor", and a caption sending higher recall "left-and-down" on an axis where
  recall is x. It is rebuilt the way the release path builds it (`generate-report
  --result-dir`, the run folder of the website's own example search, read only), so the
  SEARCH is the same one: the bundled `run_manifest.json`, `Params.txt`,
  `indexes_searched.txt`, `observed_haplotypes.tsv` and `indel_snp_cooc.tsv` come out byte
  for byte as the shipped page's, 183,207 sites and 67,115 variant-created among them.
  What moved is the report: the two embedded figures are now the committed
  `calibration/pr_curves.png` and `calibration/pr_bulge_stratified.png` byte for byte (the
  page had the 55,852 B and 124,588 B pre-fix pair), the risk-card modal is byte-identical
  to the one this release renders, the CRISPR-Bulge cells carry the `{:.6g}` text, the curated
  tables carry `Aligned_protospacer+PAM_REF`, and the footer prints report generator v2.5.
  `PostProcess/test_shared_numbers.py` now holds the page to the modal the code renders, so
  it cannot fall behind again silently -- but it is a generated file: a change to the
  rendered card or to the curated tables means regenerating it.
- **An indel row whose reference alignment is shorter than its alignment gets a reference CFD of
  0, and each chromosome's notes count such rows.** The indel post-analysis reads a row's
  reference alignment from the plain reference, from the row's start, as many bases as its target
  holds. Since 2.10.0 a row whose first base is one an insertion adds starts at the insertion's
  anchor, so the reference holds at least that base; it holds fewer than the target only where an
  insertion lies within one target of the end of a contig that ends in sequence, which hg38's
  primary chromosomes do not (each ends in 10 kb or more of `N`). The bulge-aware CFD scorer takes
  two alignments of one length: on a row with a DNA bulge it raised `IndexError: string index out
  of range` and the search stopped (the traceback in `log_error.txt`; `post_analisi_indel.sh` run
  alone went on silently), and on a row without one it scored the bases it had, up to a perfect
  1.000 for a target the reference does not hold. Such a row now gets a `CFD_ref` of 0, there
  being no reference target to score, and keeps its own CFD; one NOTE per chromosome, on stdout
  (`log_verbose.txt`), says how many, also when the chromosome's post-analysis runs in pieces. A
  row whose reference alignment is whole is scored as before. On hg38 nothing changes: every
  indel record of the HGDP + 1000 Genomes, mega and HPRC panels ends at least 10,001 bases before
  its chromosome's end, and the release gate's searches B1, B2, B6, B7 and B8, run again on
  2.10.0, hold no indel row with a short reference alignment. Found, diagnosed and fixed by Ann
  Cirincione (anncir1), PR 113.
- **The docs give the measured size of 2.10.0's image once unpacked, and of its arm64
  `.sif`.** The one-line installers' comments said "~7 GB+ once unpacked", the README "about
  7 GB on Apple Silicon, and more on amd64", and the Docker Quickstart's Apptainer step a `.sif`
  of ~1.8 GB on Apple Silicon. Measured on `pinellolab/crisprme:v2.10.0` after its release, the
  image takes 7.04 GB on Apple Silicon (`docker images`) and about 15.8 GB on amd64 in the
  containerd image store of Docker Desktop (and of Docker Engine from version 29, on a fresh
  install), which keeps the 4.84 GB download beside the unpacked image, or about 10.7 GB in
  Docker Engine's classic overlay2 store; the arm64 `.sif` is 1.71 GB. The README §1.2 and
  `install.sh`'s comment now give ~16 GB on amd64 (~11 GB on overlay2) and ~7 GB on Apple
  Silicon, `install.ps1`'s ~16 GB (Docker Desktop on Windows pulls amd64), the Quickstart
  ~1.7 GB, and `docs/RELEASE_CHECKLIST.md` records the measurement ("The image's size", D). The
  download, 4.84 GB on amd64 and 1.82 GB on arm64, and the amd64 `.sif`, 4.51 GB, are the same
  as 2.8.1's, so the docs' figures for them stand.
- **`download --help` and the download's refusal of a VCF dataset no longer call the default
  repo's `hg38_HPRC` the source of a shipped index.** The help's `--dataset` called the datasets of
  `--what vcf` and `--what build-inputs` "the SOURCE VCFs that built a shipped index", `hg38_HPRC`
  among them, and the refusal of a dataset the repo lacks said that the default repo hosts "the
  source VCFs of its prebuilt variant indexes". The default repo's
  (`lucapinello/crisprme-data`) `hg38_HPRC` is HPRC graph v2.0, the input of 2.8.1's archives:
  2.10.0's HPRC index was built from v2.1's normalised VCFs, which
  `lucapinello/crisprme_plus_indices` holds under `build-inputs/hg38_HPRC/`. Both now say so, as
  the docs have since 2.10.0, the help with the `hf download` that fetches them and where to put
  them to build; HGDP + 1000 Genomes' and the mega's VCFs in the default repo are 2.10.0's inputs
  as they are.
- **`complete-search --help` no longer says that the population-level analysis can be the faster
  beside mega.** It was, before the sites-only density guard; with the guard on, the default, the
  release gate's search beside mega took 1,003 to 1,043 s per sample against 2,307 to 2,378 s
  population-level (METHODS section 5). The help's `--population-level` now says what the README
  and METHODS say: per sample is the faster on a dense panel such as HGDP + 1000 Genomes, and
  beside mega too, and the population-level analysis can be on a small panel such as HPRC. The
  ROADMAP's open item on it is gone.
- **The web form's note says how long the first build of a reference index takes, and on how
  many threads.** Where a search first builds the reference index of its PAM, the note under the
  bulge caps said "about 20 to 35 minutes for a human genome". In 2.10.0's rebuild, on 16 threads,
  hg38's NRR index (the default PAM's) took 47 minutes, NGG's 11 and NRG's 22
  (`docs/INDEX_PROVENANCE.md`), and a web search builds on 4 threads: the note gives these
  figures and that basis, as the web interface guide does.
- **Two texts written before 2.10.0's release say what it did.**
  `seq_script/merge_panels/README.md` said that the mega's recipe, `mega_rebuild.sh`, had not been
  run genome-wide before the release: it built 2.10.0's `20-NRR_3_hg38+hg38_mega`, and
  `verify_mega_chrom.py` passed on all 24 chromosomes (`docs/INDEX_PROVENANCE.md`, Gate A).
  INDEX_PROVENANCE's check of the build's sources, `git diff db50986 v2.10.0 -- PAMs
  seq_script/merge_panels ...`, now says that against a later tag it prints that sentence too,
  text no build reads. And a comment of `PostProcess/crisprme_hf.py` said that the data repo's
  `pams/` held the NGG, NNN and NRG files only, as it did until 2.10.0's release uploaded the
  index set's 9 PAM files (12 in all).
- **The real-data checker reads a slot's haplotype past a long deletion that ends near the end
  of what it writes** (`scripts/check_indel_rows.py`). Since 2.10.0 it writes a haplotype past a
  deletion whose REF runs past the window it writes (the target and 2 x its length + 60 bases
  either side) or past the stretch a soundness unit reads (1,046 bases either side of its rows),
  but it did not follow one that ends inside either, within a target's length of its end: a
  target read through that deletion's junction ran out of bases there, and the slot was found
  without the target. The SBDSP1 search's check of 2.10.0 (the README guide, NRR, 6 mismatches +
  1 DNA + 1 RNA bulge, cap 8, per sample, HGDP + 1000 Genomes) failed so, with 5 gating
  `variant-missing` findings, every one on an alternative alignment of 23 bases: HG01790 at
  chr3:22,226,250 (+) and HG02728 at chr6:169,126,041 (+). Beside the row's deletion each slot
  holds a second one, left-aligned (chr3:22,226,279, 107 bases; chr6:169,126,096, 108), that
  takes the target's last 2 and 4 bases and ends at the window's end or one base inside it, and
  the bases after its junction are those same bases (it could be written 2 and 4 bases further
  right, clear of the target): rebuilt from the VCF, each haplotype holds its row's 23 bases at
  the row's place, and METHODS section 4 lists such a carrier (a second indel inside the target
  whose bases come back keeps the row). The search lists both, as it should: the frame it reads
  a slot over reaches past the deletion. The integrated row at chr3, one base shorter, lists
  HG01790 too and passed: its window reached past the junction. The window and the stretch now
  also reach past a deletion that ends within a target's length of their end, and before one
  that begins so near their start; only a deletion of more than 60 bases (about 1 kb for the
  stretch) can meet a target's reading and end so near. A search that left such a carrier off
  its row is now found to miss it (`carrier-missing`; the check found the slot without the
  target, and said nothing). On the search's own rows at the two sites (6 integrated and 55
  alternative-alignment rows, 24 indel row blocks), read as the gate read the run, the check of
  2.10.0 gives those 5 gating findings and this one none, in soundness and in both modes; each
  gives the same one non-gating line besides (`limit-two-indels`, completeness, HG02728 at
  chr6:169,126,042 (+)). Genome-wide on that run, in soundness as its validation ran 2.10.0's
  check, this one exits 0: no gating finding, and its 128,670 other findings are 2.10.0's line
  for line (119,217 `overlap-reading-agrees`, 9,309 `limit-overlapping-records`, 126
  `limit-two-indels`, 18 `limit-putative-carrier`). Covered by `test_check_indel_rows`
  (`AJunctionNearTheEdge`: both shapes, every end near the window's, the stretch's end, the
  mirrors, and a carrier left off, for every number of the target's bases a second deletion can
  take, up to 21 of a target of 23 and 22 of one of 24, so a margin of fewer bases than such a
  reading needs fails; each test but its controls fails on the code before) and
  `test_indel_haplotype_resolution` (the search keeps both carriers on hg38's bases, and takes
  each off with another base past the junction).
- **A DNA bulge that falls inside the PAM is no longer deleted before CRISPR-Bulge scores the
  site** (`PostProcess/cbulge_rows.py`, `PostProcess/targets_scoring.py`). Both scoring paths
  normalised the guide's PAM with a fixed three-character slice, `crrna[:-3] + "NGG"`. An
  in-place DNA bulge makes the alignment one column longer than the guide, so where the bulge
  falls inside the PAM (`...NG-G`) the slice deleted the gap: the "at most one gap" null rule
  then counted 0 gaps on a row that has one, and the model was handed a gapless 24-mer with a
  phantom base instead of that site's alignment. The fabricated score is always the higher one
  -- on the external CRISPR-Bulge benchmark it is higher on 28,704 of the 30,131 rows of that
  shape, by up to 0.633 against a true maximum of 0.00115, and it lifts 167 rows over the
  sensitive operating point, 25 over 0.1, 22 over 0.2 and 1 over 0.5 while pushing nothing
  down. `mask_guide_pam()` now overwrites the last PAM-length NON-GAP columns: it is
  byte-identical to the old slice wherever no gap sits in them, both paths share it so they
  cannot drift, and where the PAM length does not match the mask's width the old slice is kept,
  so a non-SpCas9 PAM still nulls as it did. **No result a CRISPRme search has produced moves**:
  a search anchors the PAM, so the aligner never puts a gap inside it -- over a genome-wide run
  and seven release-gate baselines, 52,153,776 aligned spacer+PAM strings across three
  alignment views, the old mask and the new one differ on none, and a gap never comes closer
  than 3 columns to the 3' end. What was exposed is an externally supplied
  list scored through `crisprme.py targets-scoring`, which is how the calibration benchmark was
  scored: 1.0% of its 2,940,588 rows carry the shape. 9 tests
  (`PostProcess/test_cb_pam_bulge.py`, the scorer stubbed, no TensorFlow) and a disclosure in
  `docs/offtarget_risk_summary_METHODS.md` section 2 of what the stored benchmark column
  therefore holds.
- **Both precision-recall figures the risk card embeds are drawn over the whole space they
  claim, and are generated in the repository.** `pr_curves.png` took CRISPR-Bulge precision
  from a weighted 300,000-negative sample of the 2,703,582 held-out negatives, so each
  precision it printed was one draw: over 20 further samples the AUPR it would have shown
  spans 0.5990 to 0.6734 and the precision at >=0.5 spans 0.6365 to 0.8874. Drawn over all of
  them it is exact -- the panel's AUPR reads 0.62 (0.622080) where it read 0.61 (0.605430), and
  its three marked points read precision 0.044931 (sensitive), 0.443099 (>=0.2) and 0.728205
  (>=0.5) where they read 0.048062, 0.411841 and 0.692401. No recall moves: the positives were
  never sampled. `pr_bulge_stratified.png` titled its CRISPR-Bulge panel "(in-domain)" and
  filtered on a benchmark column that is true on every one of the 2,940,588 rows, so the panel
  included the 6 guides the model was trained on; it is now restricted to the 40 held-out
  guides (287 positives of 2,703,869 sites) and says so. Every AP in it rises -- all <=1-gap
  0.591 to 0.622, bulge=0 0.658 to 0.684, bulge=1 0.252 to 0.285 -- because those 6 guides are
  the harder subset (AP 0.483 / 0.551 / 0.236 on their own, 72 positives), so the leak had been
  flattering nothing: it was costing the model. The CFD panel keeps all 46 guides, CFD having
  no training set, and is retitled to say which population it is; its "all <=1-gap" AP moves
  0.172 to 0.168 with the tie rule alone. Both figures now take the tie-grouped average
  precision instead of ranking equally scored rows by their position in the benchmark file,
  and the stratified panel re-scores CRISPR-Bulge at full precision, which makes its "all
  <=1-gap" AP (0.622080) the same number as `pr_curves.png`'s CRISPR-Bulge AUPR rather than
  0.007 away from it for no stated reason. Generation comes in-tree:
  `scripts/build_offtarget_benchmark.py` rebuilds the benchmark table (byte for byte against
  the file the figures were made from, once its constant `in_domain` column is cut),
  `scripts/render_pr_figures.py` builds the curve data and renders both PNGs from it with no
  RNG anywhere, `PostProcess/calibration/pr_figure_data.npz` ships with a sha256 manifest
  chaining it to the two PNGs, and `PostProcess/test_pr_figures.py` re-derives every number
  they print. `scripts/fit_calibration.py` reads its columns by header name with that: it took
  `cb_heldout` as column 11, the one after `in_domain`, so dropping the column positionally
  would have moved the read onto a sequence column and fitted the CRISPR-Bulge artifact on an
  empty set without a word. The two shipped calibration artifacts are unchanged, and the
  name-based read is verified to return the same arrays as the positional one on all 2,940,588
  rows.
- **The off-target explanation modal and `docs/offtarget_risk_summary_METHODS.md` are corrected
  against the benchmark they describe.** Eleven claims a reader acts on were contradicted by
  the measurements; every replacement was re-measured from the benchmark and from the shipped
  calibration artifacts, and nothing was refitted. The positives include each guide's own
  on-target (46 of CFD's 359, 40 of CRISPR-Bulge's 287) while the card's score arrays exclude
  perfect matches, so every published discrimination figure is measured on a population the
  deployed ranking does not contain: that is now disclosed where the numbers are read, with
  the deployment-matched values beside them (CFD AUPR 0.168306 to 0.025146, CRISPR-Bulge
  0.622080 to 0.520929) rather than restated, since restating needs a refit. METHODS' CFD
  calibration block was the superseded pre-2.7.11 fit, proven by rebuilding it, and carries the
  shipped one instead (phi 1.4653 / 0.9849 / 0.8869, decision-band phi 0.2769, coverage 89.1 /
  95.7 / 95.7 / 100). "About 90% coverage for a single novel guide" is replaced by the one band
  that falls short and by what coverage is and is not validated for. The two CFD rescue arms
  are given their measurement -- they add 9,660 and 614 sites to the 6,076-site sensitive tier,
  2.7x the panel, and recover 1 of the 14 validated off-targets it misses, the bulge arm none
  of the 10 of those 14 that carry a bulge -- in place of the opposite claim. A reversed
  caption, positives printed as site counts, and "held-out" applied to CFD are fixed, and the
  support behind each operating point is shown, the row that counts the whole held-out support
  labelled as such rather than as the sensitive tier (which carries 273 of the 287 positives at
  full precision). Four further statements the re-verification found inverted or
  mis-attributed are corrected with them: the 0.613-vs-0.62 held-out CRISPR-Bulge AUPR gap is
  attributed to its measured main term -- 54% the stored column's PAM-internal-bulge defect
  above, 26% the figure's full-precision rescoring, 20% its tie-grouped AP rule -- and no
  longer to score precision and the AP rule alone, which named the two minority terms and
  contradicted the same document's account of that defect; CFD's bulge=1 AP of about 0.01 is no
  longer called "essentially the prevalence floor" (it is about 160x a 5.75e-5 floor, while the
  same page calls CFD's own 0.168 "far above" its 1.22e-4 no-skill baseline, a 1,379x gap) but
  set against CRISPR-Bulge's 0.285 as section 3.5
  does; the refit without the on-target rows is said to LOWER the CFD >=0.5 expected total by
  about 8% (x0.92), the direction having read backwards; and the modal carries the benchmark's
  scope and its assay-detection floor, which only the document had.
  `PostProcess/test_risk_card.py` and the new `PostProcess/test_methods_calibration_numbers.py`
  read both documents against `PostProcess/calibration/*.npz` at run time and against each
  other, so the page and the document cannot drift apart again.
- **Every off-target number that appears on more than one surface now has one source, and a
  test that fails when a surface stops stating it** (and, where the test counts spellings or
  occurrences, when one copy of it drifts while another survives). Each surface had been reviewed on its own, which
  is how the same quantity kept ending up stated three ways: the 95%->99% validation-list
  ratio read 6x in the modal, ~6x in `cb_operating_point`'s docstring and 7.1x in the methods
  document, where the benchmark's own figure is 16.4x; the CRISPR-Bulge bulge=1 average
  precision read 0.25 where the figure that measures it says 0.285; 287 and 359 -- counts of
  validated POSITIVES -- were printed as counts of SITES. Reading the surfaces together
  rather than one at a time found six more. **`docs/offtarget_risk_summary_METHODS.md` 3.5**
  gave sites-listed-per-validated-site as "9 / 21 / 354 / 790" where the committed curve data
  gives **9.05 / 22.15 / 348.79 / 786.08** (22.26 at the shipped threshold), and gave the cost of
  3-decimal rounding as "~7% of validated off-targets", which is the TOTAL miss at a 5e-4
  floor (267 of 287) and not the part the rounding causes (**6 sites, 2.1 points**, 273 ->
  267); `PostProcess/cbulge_rows.py` carried the same fused "~7%". **`cb_operating_point`'s
  docstring** carried a third version of the list-growth claim, "~6x ... 206 -> 1,286 loci",
  whose worked-example counts also contradicted the methods document's measured 162 -> 1,158;
  it now gives the benchmark's own list column (2,343 / 6,048 / 99,406 sites, 9.0 / 22.2 /
  348.8 per true off-target) and leaves the worked example to the one place that states it.
  **`METHODS.md` and `README.md`** still called the shipped calibration map a "fit
  leave-one-guide-out" -- it is fit on all 46 guides at once and leave-one-guide-out is the
  validation -- still called CFD's AUPR "held-out" when CFD has no training set, and still
  rounded the coverage check to "about 90%" instead of the artifacts' 89.1% to 100% with the
  one band that falls short named. **`PostProcess/offtarget_calibration.py` and
  `scripts/fit_calibration.py`** still stated the retired "~+0.66" cross-band correlation that
  section 7 replaced with +0.91 / +0.73 / +0.79, and still equated a held-out benchmark guide
  with a novel one, which section 5 exists to deny. All are corrected. The new
  `PostProcess/test_shared_numbers.py` (39 tests) re-reads each shared quantity from the
  artifact that owns it -- `calibration/pr_figure_data.npz` for the curves, their average
  precisions, their supports and the marked operating points; `calibration/*_calibration.npz`
  for the AUPRs, their intervals, phi, the band support and the coverage;
  `cb_operating_point` for the thresholds and the label text -- and matches it against every
  copy, prose included. The list sizes and ratios are not quoted but **re-derived** from the
  curve data at run time. It also holds `docs/example-report.html` to the modal this release
  renders, so the page a reader meets first cannot fall behind the code that produces it.
  Every one of the 14 ways these surfaces have actually drifted was reintroduced one at a
  time and the suite caught all 14 -- each of those reintroductions changes the only copy
  of a value on the surface it touches, so what is demonstrated is that a value cannot
  silently LEAVE a surface; a quantity a surface states twice is held by the two helpers
  that count spellings and occurrences, not by the plain assertion.
- **`extract-flanks` promised one flank per observed haplotype in NINE places and named
  the cap in none of them; the default writes ten.** `README.md`, this changelog's `--annotate-table`
  entry above and `PostProcess/extract_flanks.py`'s own docstring each said a row with
  several distinct ALTs "keeps every one of them in the companion FASTA/TSV: none is
  dropped", and mentioned `--max-haplotypes` only as something that trims the `--alt-list`
  CELL. The two surfaces a user meets FIRST made the same promise and named no cap at all:
  the opening summary of `extract-flanks --help`, and the subcommand's description in
  `crisprme.py`, both of which said the tool writes "one flank per DISTINCT observed
  haplotype" while listing `[--max-haplotypes 10]` in the usage line above it. It trims the files: `site_entries` truncates the haplotype list to
  `--max-haplotypes` (default 10) before anything is written, which the tool's own
  `test_the_cap_keeps_the_count_and_says_what_it_left_out` asserts -- three sequences
  written of six at `--max-haplotypes 2`. On the 1,000-row shortlist those surfaces quote,
  the cap binds on 11 rows at the 32-mer and on most of them at `--window 200`, where the
  median site has 22 distinct ALT sequences; someone ordering oligos off the companion
  files would have been short on exactly the busiest sites. `METHODS.md` section 7.1, whose
  column is headed "sequences written", was the one surface that already had it right. All
  three now say that the cap is on those two files, that `--max-haplotypes 0` writes every
  one, and that `flank_alt_count` / `n_haplotypes` is the true total either way;
  `PostProcess/test_extract_flanks.py` holds all of them to it (5 tests, 162 in the suite).
  The check that matters is made per OCCURRENCE and not per file: every "one flank per
  distinct observed haplotype" in the tree has to name `--max-haplotypes` within a
  paragraph of itself. A per-file check -- "the README mentions the flag somewhere" --
  passes while the sentence a reader actually meets says none of it, which is how most of
  the nine survived a pass that was looking for them. Two smaller versions of the same
  mistake were caught by the check itself: an earlier `--help` assertion that the usage
  line's `[--max-haplotypes 10]` satisfied, and a plain-substring form of the pattern that
  missed three occurrences outright because Markdown puts `**` inside that phrase and the
  line wraps there. The pattern now tolerates emphasis and wrapping, and a test pins that
  it still matches the plain form.
- **Two assertions of the shared-number suite could not fail, and one guard missed the
  occurrence it was written for.** `test_the_ninety_nine_percent_ratio_is_sixteen_fold_on_
  every_surface` ended in `assertIn(f"{round(ratio)}", surface)` -- the two characters "16",
  which the modal's own "0.168" contains; and the support counts were asserted bare as "46"
  and "40" against a 260,999-character modal of which 249,128 are the base64 of two PNGs,
  where "16" occurs 146 times, "46" 75 and "40" 41. The modal is now stripped of its image
  payloads before any prose assertion (the images are checked as images, by sha256), the
  ratio is asserted in the spelling each surface writes, and the support counts in their own
  phrases. `assertOnEvery` counts occurrences and takes `times=n`. **`scripts/
  fit_calibration.py`** still called the per-held-out-guide coverage "(one novel guide)" 118
  lines below the docstring that says it is NOT the novel-guide case; the guard added with
  that docstring banned two spellings with an "=" and missed this one, so it is now a rule
  about the claim: in both calibration modules every line that mentions a novel guide has to
  deny it.

## [2.10.0] - 2026-11-19

CRISPRme 2.10.0 is released with CRISPRitz 2.10.0, and from this release the two share their
major.minor version (Changed). The main changes, each told in its entry below:

- **The engine and the indexes.** CRISPRitz 2.10.0 writes index format 2, which holds the sites
  at contig ends and `N` runs that format 1 loses. It codes every allele of a split
  multi-allelic site (`Q` where the alleles cover A, C, G and T), reads every record's `AF`,
  reads REF and ALT in either case, and cuts fake-indel windows of 30 bases on either side of
  an indel (25 and 27 up to 2.9.1). The published indexes are built again with it, as the index
  set of 2.10.0 lists them (Added; the general index serves the searches of `NNN_3`, which is not
  built again), under a name that gives the guide length and the side of the PAM
  (`20-NRR_3_hg38+hg38_HGDP1kGP`), in a Hugging Face repo of their own,
  `lucapinello/crisprme_plus_indices`. The archives of 2.8.1 stay where they are. The HPRC
  panel is built from HPRC release 2's Minigraph-Cactus graph v2.1, where 2.8.1's was built from
  v2.0 (Changed). The rebuild ran on 2026-11-14 and 2026-11-15, and the release's gates checked
  what it built before anything was published (Changed; METHODS §11, `docs/INDEX_PROVENANCE.md`).
- **The defaults.** SpCas9 NRR is the default PAM and index (it was NRG), and a search given no
  bulges takes 1 DNA + 1 RNA bulge, `assembly-search` included.
- **Indel rows.** A row that starts inside an insertion starts at the insertion's anchor, and
  the merge takes the rows of one insertion for one site. An indel row's variants are numbered
  along its target. `PAM_creation` is read wherever in its repeat the VCF writes the indel, and
  a PAM wholly made of inserted bases is created. A per-sample SNP row no longer
  lists a carrier whose haplotype holds an indel that changes the target.
- **Speed.** Coding every allele makes the immunoglobulin loci dense. An exact haplotype
  pre-check, a carriers-first check on the indel side and a post-analysis in pieces over the
  search's threads give the same rows about ten times faster (the README guide's per-sample
  search of chr22). Genome-wide, on 32 threads, the release gate's searches took 0.95 to 1.30
  times 2.8.1's time per sample on HGDP + 1000 Genomes, 0.90 and 0.96 on HPRC and 1.18 to 1.21
  on the mega, and its population-level search of HGDP + 1000 Genomes with NRG 2.20 times (a
  known limit, under Changed). A search above 1 DNA + 1 RNA bulge on such an index is warned of,
  unless a cap of 3 total edits or less keeps it near the default's cost.
- **Population-level rows and the mega.** The carrier gate checks a population-level row's
  variants against phased haplotypes, and the report ranks a combination no haplotype carries
  after the others. The mega is rebuilt from the records the enricher reads, with a density
  guard and a frequency bound that ranks its least likely combinations after the others.
- **A check of the indel path on real data.** `scripts/check_indel_rows.py` checks the indel
  rows against haplotypes it writes from the VCF itself. It is a release gate.
- **Known limits.** They are stated, with their scale where it was measured, under Changed and in
  METHODS §10 ("Known limits of 2.10.0"). A haplotype scan of the dense regions, planned for
  CRISPRme 2.10.1 with no index rebuild, is to lift the largest of them in a per-sample search:
  searches above 1 DNA + 1 RNA bulge there.

### Added
- **CRISPRme reads index format 2, the format CRISPRitz writes from 2.10.0.** An index of format
  2 (CRISPRitz's `docs/INDEX_FORMAT.md`) opens and ends with a magic, records in a header the
  build PAM, the side of the guide it is on, the guide length and the budget, and holds the sites
  an index of format 1 (CRISPRitz up to 2.9.1, every index published until the rebuild for this
  release) cannot: a site whose guide lies within a few bases of a contig end or an `N` run, a
  PAM on a contig's last base, and, PAM-less, a PAM within *K − L* nt of a contig end under
  `--prune-pam` (METHODS §9). CRISPRme 2.8.1 refused every such index ("this CRISPRme reads index
  format 1 only"), and 2.8.0 aborts on one. A search now takes one where the installed CRISPRitz
  reads it, its guide length and side read from its header; under CRISPRitz 2.9.1 it stops with
  one ERROR that names both: `ERROR: <index> was built by a newer CRISPRitz (<file> is in index
  format 2, which CRISPRitz 2.10.0 and later write) than the one installed here, CRISPRitz
  2.9.1, which reads index format 1 only. Install the CRISPRitz this CRISPRme installs with ...`.
  An index of a format newer than 2 is refused as before, naming the formats this release reads.
  Through the real CLI on a synthetic genome of perfect, mismatched and bulged sites at contig ends
  and beside `N` runs, with SNPs and indels by them (`test/index_format2/check_boundary_rows.py`),
  with development builds of CRISPRitz 2.10.0, with and without the four-allele code Q, alike:
  every search -- reference, and variant per-sample and population-level, NGG and the 5′ TTTV, and
  NGG under `--prune-pam` off an 8-nt flank -- ends with nothing on stderr; every row is its
  genome's bases at its coordinates, in each of its three alignments (highest CFD, fewest
  mismatches and bulges, highest CRISPR-Bulge score); the results hold every row of the same
  searches with CRISPRitz 2.9.1 (13 against 6 NGG rows, 2 against 0 TTTV rows, each row more at a
  boundary) but the one 2.9.1 reports on the wrong strand (a − strand PAM at a contig's first
  base); and the 8-nt flank gives the dedicated index's 13 rows (with 2.9.1, 5 of its 6). On hg38
  chr22 (five guides -- `ACTGAAATCTGTAAGCAGGC`, TRAC, EMX1, VEGFA site 3 and one whose perfect
  match starts right after an `N` run -- NGG, 4 mismatches + 1 DNA + 1 RNA bulge, per-sample over
  300 HGDP + 1000 Genomes samples, and a reference search; measured during development, with a
  build of CRISPRitz 2.10.0 whose fake-indel windows were still 2.9.1's 25/27), the indexes
  CRISPRme 2.8.1 built with CRISPRitz 2.9.1 (format 1) give 10,927 per-sample and 9,210
  reference rows with CRISPRitz 2.9.1, and the same rows, byte for byte, with CRISPRitz 2.10.0,
  which adds the note below; built again by `build-index-only` with 2.10.0 (format 2), they give
  every one of those rows and one more, that perfect match at chr22:11,118,987, which no index of
  format 1 holds (10,928 and 9,211 rows); and a search of them by 2.9.1 stops with that ERROR,
  exit 1. The reference rows are 2.8.1's. Of 2.8.1's 10,942 per-sample rows, 10,752 were the
  same byte for byte, and the other 190 differed as entries under Fixed and Changed say: 54
  started on a base an insertion adds, 35 of which start at its anchor (as 34 rows: two were
  copies of one target inside one insertion) and 19 are now an alternative alignment of a row
  there; 16 are gone or differ by the carriers whose haplotype holds an indel in the target, whom
  a SNP row no longer names (5 and 11); 31 more, within 25 bases of an indel row, change with the
  site the merge now gives that row (4 gone, 27 differ; 14 rows there are new); 16 number an
  indel's variants along its target or give `PAM_creation` by its placement rule (13 and 3); and
  73 differ only in the order of their rsID and AF lists (66), a dense window's note (3; Changed)
  or a CRISPR-Bulge score's last digit (4). Such a score can differ in its last digit from one
  batch of the scorer, or one machine, to another: so do 7 per-sample rows and 1 reference row
  of the indexes built again.
- **The indexes of 2.10.0 have a Hugging Face repo of their own, and each variant panel's
  Dictionaries and genotype store are published and fetched once.**
  - **The location.** Every index of index format 2, which CRISPRme 2.8.1 refuses and 2.8.0
    aborts on, or named for its guide length and side, goes to and comes from
    `lucapinello/crisprme_plus_indices` (`crisprme_hf.FORMAT2_HF_REPO`), which no earlier
    release points at: `publish-index` routes it there by itself, by the format its `.bin` files
    are in, and refuses to publish one in `lucapinello/crisprme-data` or
    `lucapinello/crisprme-data-general-index`, the repos 2.8.1 reads, even when named; `download`
    of such a name fetches it there; `download --what build-inputs` fetches 2.10.0's
    enriched-genome kits there (2.8.1's, enriched by CRISPRitz 2.9.1 with one allele of a site and
    narrower fake-indel windows, do not match 2.10.0's Dictionaries); `download --what
    genotype-oracle` takes this repo's stores first, and 2.8.1's where it holds none; and the
    web's Settings catalog lists this repo's indexes, no longer 2.8.1's (merged from two repos up
    to now). The archives of 2.8.1 stay where they are, with a note on their cards that newer
    indexes exist; `download` still fetches one by its name, and names first, before fetching
    it, the index of 2.10.0 that replaces it, read offline from the index set (below): its build
    of 2.10.0, or the index that serves its searches where it is not built again (`NNN_3_*`: the
    general index `20-NNNNNNNN_3_*`, at the same speed; NRG on HPRC and mega: NRR there, pruned to
    NRG, which gives the same rows more slowly than a dedicated NRG index: in the engine's search
    of chr22's reference sequence, three NRG guides at 4 mismatches + 1 DNA + 1 RNA bulge, 107
    against 57 s wall and 380 against 110 s CPU); and an
    index of 2.10.0 not found says where it was looked for (the repo of index format 2, then
    `lucapinello/crisprme-data`). `download --what all` fetches the
    default reference index `20-NRR_3_hg38`, and 2.8.1's `NRR_3_hg38` where it cannot (saying
    so, and naming no index of 2.10.0 in its place: the default is that one). Every
    advice that names an index to download names 2.10.0's (`20-NRR_3_hg38+hg38_HGDP1kGP`;
    complete-test, the search's refusals, the setup and download help, the per-sample banner,
    the report, the one-click installers).
  - **Once per panel.** A variant index of format 2 is published without its panel's
    Dictionaries: its archive holds the index, its `_INDELS` index and a manifest that names the
    panel's **Dictionaries bundle** (`dictionaries-bundle_<vcf>.tar.gz`: `registry_`,
    `log_indels_`, `indel_genotypes_`, mega's `indel_af_`, a classic publish's `dictionaries_`,
    and the samplesID lists) and its genotype store (`genotypes_<vcf>.tar.gz`) by name and
    fingerprint (`crisprme_hf.companion_fingerprint`: the SHA-256 of one line per file, its path,
    size and SHA-256, a gzip header's timestamp read as zeros, which no reader uses). Each
    companion goes up with a record of what it holds (`<name>.json`) once: `publish-index` of a
    panel's next index finds it in the repo, the same, and uploads the index alone; one built
    against another build of the panel's Dictionaries is refused before anything is uploaded,
    and `--replace-companions` replaces them for a panel built again as a whole. `download`
    installs each once per panel: kept, and not fetched again, where the install holds it with
    the fingerprint the index's manifest names (`Dictionaries/.<name>.json` records it and the
    indexes installed with it); a repo's companion that is not that one is refused, nothing of
    it installed; an archive of 2.8.1, which carries its own build's Dictionaries, is refused in a
    working directory that holds a bundle of its panel, and a bundle that replaces another
    build's Dictionaries names the installed indexes that read them. Up to 2.8.1 every variant
    archive carried its own copy of the Dictionaries (16.5 GB of each HGDP + 1000 Genomes
    archive), every install replaced them, and `publish-index` re-packed and re-uploaded the
    genotype store with every index; for the seven HGDP + 1000 Genomes indexes of 2.10.0's set that
    is six copies of about 16.5 GB not uploaded, and an install of a second index of a panel
    fetches its own archive (and its PAM's reference index where that is not installed, as
    every variant index does), not the Dictionaries again. An index of format 1 is
    published and installed as before. The catalog no longer lists an `indel_genotypes_`
    companion as an index (the phased indel genotypes `publish-index` has uploaded since 2.8.1).
  - Covered by `PostProcess/test_panel_companions.py` (a fake hub that keeps its repos in a
    folder: the routing, the catalog, the first and the next publish of a panel, another build
    refused and replaced, a gzip timestamp, an index of format 2 never in a repo of 2.8.1, an
    index of format 1 unchanged; the first and the next download of a panel, `--no-genotypes`, a
    complete install that costs no call, a companion that is not the index's refused, an
    archive of 2.8.1 refused over a bundle, a bundle over another build's Dictionaries named;
    the successor of an archive of 2.8.1, and what a download says of it: the general index as
    fast for NNN_3, NRR slower than an NRG index on HPRC and mega; 26 of its 28 tests fail on the
    code before this change, the other two pin 2.8.1's behaviour), `test_legacy_index_access` (the
    catalog of this release, the repo of 2.8.1 still listed when named), and the advice and
    installer tests of
    `test_defaults_and_index_flex`, `test_bulge_cap`, `test_index_resolution`,
    `test_generate_report` and `test_build_index_only_atomic`.
  - **A search refuses an index of one build beside another build's indel logs.** A data folder
    upgraded from 2.8.1 can hold an index of 2.8.1 beside the Dictionaries a download of 2.10.0
    installed in place of its own (the download says so on stdout), or, the other way, an index
    of 2.10.0 beside Dictionaries of 2.8.1 put back. complete-search refuses such a search before
    it writes anything, for each dataset of the search: it reads the variant index the search
    takes against the dataset's indel logs, chromosome by chromosome, by their fake-indel windows
    (25/27 for an index of 2.8.1, of index format 1, 30/30 for 2.10.0's: those its INDELS index
    records, or, for an index of 2.8.1 whose INDELS index is not there or was built since in
    format 2, its own format, as the search script builds an INDELS index that is not there from
    the fake-indel genome in place), and says in one line which build each is and what to do:
    search the index of 2.10.0 that replaces it (named, with its download command), and remove
    the old one (its `rm -rf`, quoted for bash and zsh), or keep each build's indexes in a data
    folder of their own (`PostProcess/index_dictionaries.py`;
    `docs/TROUBLESHOOTING.md` section 16). The search script, which the web app launches, refuses
    it for every dataset of the search before it searches the first. Each release's own pair
    runs, as does an index of 2.10.0 built from 2.8.1's enriched-genome kit beside that kit's
    Dictionaries. Up to now such a search ran on, its SNP rows read with the other build's
    carriers and frequencies, until its indel search refused the INDELS index chromosome by
    chromosome, hours later. The check reads the Dictionaries by their indel logs alone, which a
    download of 2.10.0 replaces: not the per-sample dictionaries 2.8.1's `build-index-only` wrote
    (`Dictionaries/dictionaries_<panel>`), which 2.10.0's Dictionaries bundle does not carry, so a
    download leaves them in place, nor 2.8.1's genotype store (`Dictionaries/genotypes_<panel>`),
    left where 2.10.0's is not installed (`--no-genotypes`, or a fetch that failed) and taken for
    installed by a later download of that index. A search of an index of 2.10.0 reads both where
    they are, so remove them after installing 2.10.0's index of a panel built or installed with
    2.8.1 in that data folder (the genotype store unless the download installed 2.10.0's), or
    install 2.10.0's indexes in a data folder of their own (`docs/TROUBLESHOOTING.md` section 16).
    So too the dataset's enrichment in place, where the search reads it: a search with no bulges
    scans the enriched genome (`Genomes/<genome>+<panel>`), where it holds every chromosome of the
    genome, in place of the variant index, and a search builds from it an index it lacks. 2.8.1's
    `build-index-only` leaves a panel's enrichment in the data folder, of every chromosome of the
    genome it was given, which a download of 2.10.0 does not replace (its WARNING named it, and
    said only that a build refuses it), and a search with no bulges, the web's or `complete-search
    --bDNA 0 --bRNA 0`, scanned it with the Dictionaries of 2.10.0, unchecked (the PP-14 review,
    round 3). 2.8.1's enriched-genome kits hold chr1-22, X and Y alone: beside all of hg38 such a
    search searches the index, and only a build of an index from the kit reads it. Both refuse the
    enrichment now, before the first dataset is searched, by its fake-indel genome against the
    indel logs (`index_dictionaries.enrichment_refusal`), whether or not `build-index-only` marked
    it unfinished: it marks the fake-indel genome alone while it puts the SNP codes on one in
    place, a mark a search whose INDELS index is in place never looks at, and the check took it
    for one the search refuses and let such a search scan another build's enriched genome (the
    PP-14 fix review, round 1). What tells an enrichment's build is its fake-indel genome, cut at
    the windows of the CRISPRitz that enriched it, and nothing else in it, as two enrichments of
    one VCF of chr22 show (CRISPRitz 2.9.1 and 2.10.0: the same files, enriched genomes of the same
    sizes and headers, no file of the enricher, its `change_version.txt` staying in the engine's
    own output; the enriched genomes differ only at the 43,389 positions the VCF writes on several
    SNV records, and the fake-indel genomes in their windows). The refusal gives the enrichment's
    `rm -rf`, after which a search with no bulges searches the index, and the kit of 2.10.0 to put
    in its place; the download's WARNING says that a search with no bulges scans it where it holds
    every chromosome of the genome, and section 16 names it among what to remove after installing
    an index of 2.10.0 in a data folder of 2.8.1. A search with bulges of an installed index and
    its INDELS index reads no enrichment, and runs.
    Covered by `PostProcess/test_index_dictionaries.py`: each case on fixtures, and the real
    complete-search and search script against `test_build_index_only_atomic`'s stub engine, on a
    dataset `build-index-only` built, then with another build's indel logs, with another build's kit
    and logs beside the index with its INDELS index removed, in a search of two datasets, the
    second of another build's logs, and, with no bulges, with the index and the Dictionaries of one
    build beside the enrichment of another, alone and second of two datasets, its fake-indel genome
    marked unfinished or not.
- **An enriched-genome kit's member list** (`scripts/kit_members.py`): the md5 of each file a
  kit (`build-inputs/<dataset>.tar.gz`) holds, by its path in it, in `md5sum`'s format, from the
  folders the kit packs or from the tarball. The tarball is not byte-reproducible (tar records
  each file's time, owner and listing order), so its `SHA256SUMS` proves that a download is the
  published file, and the list, `build-inputs/<dataset>.members.md5` beside it, what the kit holds,
  the same for any packing of the same files: `md5sum -c` checks a kit once unpacked. Covered by
  `PostProcess/test_kit_members.py`.
- **The index set of 2.10.0, the rebuild manifest** (`seq_script/rebuild/index_set_2.10.0.tsv`,
  `seq_script/rebuild/README.md`; the lean set decided on 2026-11-08). Every archive the rebuild
  builds and publishes, one line each, with its panel, PAM file, PAM, side, spacer length, N, the
  build's bulges, the archives of 2.8.1 it replaces, and its build and publish commands: SpCas9 NRR
  20-nt on the reference, HGDP + 1000 Genomes, HPRC and mega; NGG and NRG 20-nt, the general
  PAM-less index (an 8-nt 3′ flank, 20-nt guide), SaCas9 NNGRRN 22-nt and Cas12a TTTN 5′ at 20 and
  23 nt, each on the reference and HGDP + 1000 Genomes; every index of N = 3 (up to 2 bulges of
  each type, the web's ceiling); each panel's Dictionaries bundle, genotype store and phased indel
  genotypes (HGDP + 1000 Genomes, HPRC; mega, sites-only, a bundle alone); and the enriched-genome
  kits. `NNN_3` is not built again. The rebuild follows it, one working directory per panel so that
  a panel's indexes share its one Dictionaries, each with hg38 in `Genomes/hg38` as most of 2.8.1's
  indexes were built: all of it (455 contigs, as `download --what genome` installs it)
  for the reference indexes and HGDP + 1000 Genomes (2.8.1's NRR, NGG and NNN indexes of the panel;
  its NRG index held 24), its chromosomes chr1-22, X and Y alone for HPRC and mega (the 24 contigs
  of 2.8.1's indexes of those panels; mega's recipe refuses a genome folder that holds any other
  FASTA). The rebuild's readiness check runs
  `seq_script/rebuild/check_index_set.py` before any build: each PAM file gives its row's PAM, side
  and spacer; N is the build's bulges + 1; each name is the one `build-index-only` gives the build
  (`index_fit.index_name`), and routes to the format-2 repo; each index serves its own guide at 2 +
  2 bulges (`index_fit.fits`); each variant index's reference index is in the set; each panel has
  its companions once; every index archive of 2.8.1 is replaced by exactly one archive of the set,
  the one a download of it names; every build and publish command is one bash reads (`bash -n`: a
  note has a column of its own, and a panel companion, which the panel's first build writes and its
  first `publish-index` uploads, has no command, `-`), and one the rebuild runs as written: from
  the repository's root, each on its own (a `cd` only inside `( )`, so no command moves the next),
  a recipe called by its repository path and given every input it would otherwise read from a path
  it was written with (the cluster's, or its working directory's), each build first copying its PAM
  file from the repository's `PAMs/` into its working directory's, `crisprme.py`, `hf` and `pigz`
  run in the release image (`$RUN`), each command in its own panel's working directory, with the
  variables the README lists, each read by a command; every upload to the format-2 repo, which
  every publish command names (`hf upload <repo>`, `publish-index --hf-repo <repo>`: the image the
  indexes were built with, of CRISPRme `db50986`, which the publish runs in too, routes an index of
  format 2 by its own code to the name the plan had given the repo, which is no repo's), no token
  in a command, and every variant index published `--dictless`, so that a panel's indexes name one
  Dictionaries bundle. `--commands build` and `--commands publish` print the rebuild's two halves,
  a script each: the build half publishes nothing, and the publish half, which builds nothing, is
  run after the gates and the PI's go (the one script of the audit published straight after
  its builds, before any gate, wherever a token or a node's cached login could upload: PP-2 of the
  release). Each stops before its first command where one of the variables its commands read is
  not set or, the build half, a working directory's genome folder is not what the rebuild builds
  on (HGDP + 1000 Genomes' not the reference's; HPRC's or mega's holding a FASTA but chr1-22, X
  and Y, or not those of the reference's; mega's merged VCFs not of its genome folder's
  chromosomes; a test genome of chr22 runs), and at the first command that fails (each ends in
  `|| exit`: `set -e` does not stop at a command of an `&&` list but its last; and the HGDP + 1000
  Genomes and HPRC recipes now stop at a step that fails, under Fixed). A re-run of a half skips
  each row it ran to its end (a mark in the row's working directory, `.rebuild-2.10.0/`), and the
  build half passes a kit whose `SHA256SUMS` holds, which its command writes last; nothing else:
  mega's recipe writes every part of the dataset before its last step, its checks, so a build that
  failed them leaves them all, and its line, run again, runs the recipe, which refuses a working
  directory that holds any of them. `--panels` prints the rows of the working directories it names
  alone, for the node that holds them: the publish runs on each node, `--panels HGDP` on the one
  of HGDP + 1000 Genomes and `--panels REF,HPRC,MEGA` on the other's. A part of the build half
  checks the genome folders of its working directories as the whole half does, against `$REF`'s,
  which it asks for where it names no row of the reference's (it reads it, and writes nothing
  there). `$REF`'s `Genomes/hg38` is hg38 of its own: the reference's working directory, a copy,
  or links to the FASTAs of another such folder. A `$REF` of links to `$HGDP`'s own FASTAs, as the
  D7 plan's stub on the node of HGDP + 1000 Genomes is, checked `$HGDP`'s folder against itself (a
  FASTA missing there was missing from `$REF`'s too), so the build half, whole or a node's part,
  stops on a `$REF` that is the genome folder of a panel it checks, or holds a link that leads into
  one at any hop (that folder's own FASTAs links too), or holds a link to nothing. The lines of the
  build half are the manifest's, as the rebuild of 2.10.0's indexes ran them (md5
  `7389f7e234d4e617860f8f9b34abdc49`). The publish half uploads with the release image's own `hf`
  and a token given in the environment, `HF_TOKEN`: the
  image sets `HF_HUB_DISABLE_IMPLICIT_TOKEN=1`, so the kits' uploads (`$RUN hf upload ...`) sent no
  token and failed as documented, after the indexes had gone up (PP-1 of the release). It exports
  `APPTAINERENV_HF_HUB_DISABLE_IMPLICIT_TOKEN=0` and `PYTHONNOUSERSITE=1`, and checks before its
  first upload that the token is set, reaches the image and is sent there, that the `hf` it runs
  is the image's own (beside its `crisprme.py`), that the token authenticates and that the repo is
  there (`hf` creates a repo that is not), stopping with exit 2 and what to do where one fails;
  no line of its checks expands the token, so a trace (`bash -x`) writes none. The check runs the
  two halves dry, then each again, every program they call stubbed, in temporary working
  directories that hold the genome folders and sources the rebuild takes, from a copy of the
  repository's root made of links: each runs to its end only where every script it calls is
  there, every PAM file a build reads is in place and every file a publish uploads is where the
  command says, run again does nothing again, and writes nothing into the repository's root. mega's build calls
  `seq_script/merge_panels/mega_rebuild.sh`, the recipe of its full rebuild (below), from the
  merged VCFs `mega.<chr>.afmax.vcf.gz`. Covered by `PostProcess/test_index_set.py`, which mutates
  the set and its commands and checks that each mutation is found: by the check and the dry run
  where both can see it, by the dry run alone (a kit uploaded from the repository's root, or packed
  into it), and by the check alone where the dry run cannot (an input left to a recipe's default, a
  variable the rebuild does not set or no command reads, another panel's working directory, a
  pending script the tree holds, an upload to another repo, a token, a variant index published with
  its per-sample dictionaries, and the set's own errors); and which runs the script on genome
  folders the rebuild does not take, where it stops before its first command. The PAM files the set
  builds ship in `PAMs/`: `20bp-NNNNNNNN-NO-PAM.txt` (the general index), `22bp-NNGRRN-SaCas9.txt`
  and `20bp-TTTN-Cas12a.txt`; and so do PAM files for the searches its indexes are published for,
  which no shipped file gave: `22bp-NNGRRT-SaCas9.txt` (the CEP290 guides, served by the 22-nt
  NNGRRN index, pruned) and `20bp-TTTV-Cas12a.txt` (served by `TTTN-20`). `download --what pams`
  installs the data repo's `pams/` (and the default `20bp-NRR-SpCas9.txt`), so the release uploads
  these there (`docs/RELEASE_CHECKLIST.md`); until then the web of a working directory set up by
  `download` offers none of them. `crisprme.py setup` wrote its own `22bp-NNGRRN-SaCas9.txt`, with
  a 23-nt guide (25 N, then GRRN), over the shipped one: it now writes the shipped file's 22-nt
  guide (`test_setup_legacy_database`).
- **Every index CRISPRme builds records what it holds, in `.index_meta.json`.** `build-index-only`,
  a search's own build and each sub-index of an INDELS index write the index format, the build
  PAM, its side, the flank and guide lengths, the budget, whether the PAM is all `N` and whether the
  index holds the four-allele symbol Q, and the CRISPRitz and CRISPRme that built it, into the
  index folder. Each value comes from the index's own `.bin` headers where they hold it (format 2
  holds them all); an index found in place gets a record of what it holds itself, and keeps one
  it has. It is a dot file, as `.pam_build` is: `crispritz.py search` refuses an index folder that
  holds any other file but a `.bin`, with an ERROR on stdout, no targets file and exit 0 (CRISPRitz
  2.9.1 and 2.10.0 alike, measured). `publish-index` puts the index format, and the record, on the
  archive's manifest, and `download` says which format an archive is in.

- **Q, the code of a variant position whose reference base and SNP ALTs hold all four bases, is read
  as every base wherever CRISPRme reads a variant code; N stays a gap that matches nothing.**
  CRISPRitz 2.10.0 writes Q at such a position, where 2.9.1 coded the reference base
  and the ALT of the position's last split record alone or, for one VCF line listing three SNP ALTs,
  wrote N and lost every target through the position. The SNP post-analysis decomposes a Q column
  into each ALT's carriers and loads the dictionary keys of a target whose only code is Q (it took
  such a target for a reference row, with Q in its DNA column and no carrier); the PAM filter of a
  PAM-less or wider index keeps a target with Q in its PAM; the SNP overlay copies Q onto the
  fake-indel genome's flanks and the indel path resolves it per carrier; the site rule CRISPRme
  checks an index's trees against (`crispritz_bins`) reads a FASTA holding Q and matches it to every
  PAM base; and the population-level lower bound (`twopass_find`), the cluster sort and the guide
  extraction from a sequence take it. A Q stands for every base, so it cannot say which position it
  codes: at a bulge boundary, where the target's column can be read against a neighbouring position
  (#139), a Q column admits that position's ALTs only where they and its reference base hold all
  four bases, an ALT that no sample carries counted, as CRISPRitz codes it (a sites-only dataset's
  admits every ALT its registry lists, as each of its columns does: see Fixed), and of them only
  the bases: an ALT that is no base, such as the `*` of a spanning deletion (in a GATK joint call),
  which the dictionary of CRISPRitz 2.10.0 lists, is no allele of a Q, as of any other code (a row
  that took it would hold `*` in its DNA column, which the CRISPR-Bulge scorer cannot read, and
  the scorer's whole batch of up to 100,000 rows would get no score). The dictionary lists such
  an ALT; the Tier-0 registry holds no record of it, and
  lists the positions of four bases in its manifest (`four_base_positions`), so that the tiers
  alone, the layout of every published index, read such a position as the dictionary does. Checked
  through the real CLI on an HPRC kit (hg38 chr22:1-17,950,000 and the normalised HPRC records up to
  17,949,000; TAGGGAAGTTAGGGAGGTTA, NRG, 4 mismatches + 1 DNA + 1 RNA bulge, per sample): of its 17
  positions of four bases, chr22:17,877,081 holds T>A (8 copies), T>C (none) and T>G (46). On the
  tiers alone no row named it, and the table held 432,738 rows against the dictionary's 439,108; it
  is now the dictionary's, byte for byte, T>A on 648 rows (8 carriers) and T>G on 6,220 (44). Each
  of the search's 8,129 Q columns, 8,108 of them in an alignment with a bulge, is read against a
  position of four bases. Covered by `PostProcess/test_site_alleles.py`, with the real
  `new_simple_analysis.py` on tiers and dictionaries the repository's own compilers build.

- **The carrier gate: a population-level row's variant combination is checked against phased
  haplotypes, and the report ranks a combination no haplotype carries after every other row, never
  dropping it.** A population-level row takes, per variant window, the alleles that match the guide
  best and lists every carrier of any of them, so two or more of them can sit on no one haplotype:
  no individual has the sequence the row reports, and, being the best-matching, it ranked first.
  After writing the integrated results the search now reads each row's variants (each of its three
  alignments) in the dataset's own phased genotypes, SNPs and indels
  (`Dictionaries/genotypes_<vcf>/`, `indel_genotypes_<vcf>/`;
  `PostProcess/haplotype_prioritizer.py`), and gives each a tier: **A**, two or more variants one
  phased haplotype carries together, with no indel of the store on that slot that takes the
  target's bases off it, as a per-sample SNP row reads its carriers (Fixed): one whose REF holds a
  variant's base at another position does, one at a variant's own position, a phasing artefact,
  does not (states `one haplotype`, and `phase not known` where only unphased calls, or two ALTs of
  one position on one slot, show it), or that a haplotype reaches
  the alignment's CFD without (states `same score`, `same score, phase not known` and `same score
  as the reference`): an allele the worst case takes can leave the CFD the row reports (its three
  decimals), the alignment's mismatches and its PAM as they are -- one at a PAM base the search's
  PAM leaves free, a mismatch for a mismatch the
  CFD table scores alike -- and then a haplotype carrying the rest, and nothing else inside the
  alignment that changes them, has the row's off-target at the row's score (the companion's
  `Scoring_variants` column names the variants the score needs). The guide's side of an alignment
  writes its PAM as `N`, which every base matches, so the PAM region is read against the search's
  own PAM (the search gives the gate its PAM file): without an allele the PAM needs there is no
  off-target at the site at all. The CFD gives this state to the alignments it scores (the
  highest-CFD one, which the report ranks by, and the fewest-mismatches one), not to the one ranked
  by CRISPR-Bulge score, which the gate does not read (the model is not run again) and which an
  allele the CFD never reads does change; **B**, one variant; **C1**,
  two or more variants, each in the panel, that none of its haplotypes carries together nor
  reaches the row's CFD without, with E,
  the haplotypes expected to carry them together if they were independent (below 3, the state is
  `too rare to tell`), or variants, a single one too, every haplotype carrying which has an indel
  that takes the target's bases off it (`indel in the target`); **C2**, a variant not in the panel,
  which cannot say (the frequency bound, the product of the variants' frequencies >= 1e-06 and the
  rarest >= 0.001, is shown; in a search of a sites-only dataset a combination below it is ranked
  after the others, an entry below, and elsewhere it is information only). The gate changes no
  row: it writes
  `..._carrier_gate.tsv` beside the integrated results (one line per alignment that uses a variant)
  and `.carrier_gate.json`. The report ranks a C1 row after every other row in the views ranked by
  the score of the alignment that is C1: a row whose highest-CFD alignment is C1 leaves the
  top-1000 by CFD, panels (a) and (b) of Section 2, the validation panel's CFD thresholds and the
  risk card's CFD bands, and is listed in a table of its own after the top-1000
  (`unobserved_worst_case.tsv` holds them all; its caption
  counts the perfect matches among them); a row whose highest-CRISPR-Bulge alignment is C1 leaves
  the top-1000 by that score, panels (c) and (d), and the validation panel's CRISPR-Bulge
  thresholds, as the risk card's
  CRISPR-Bulge bands. The two alignments of a row need not be the same one, so a row of the
  demoted table can keep its place in the views ranked by CRISPR-Bulge score, and the other way
  round. The panel's totals (its off-targets, perfect matches and variant-created
  off-targets) and `run_manifest.json`'s counts are of every row, as the Section-1 matrix's, and a
  row of the panel's table says how many rows its thresholds, the panel and the risk card leave
  out. A, B and C2 rows keep their place (but for a sites-only dataset's C2 combinations below
  the bound), and the `Observed` column says what the gate found (see Changed). The inputs card
  has a **Carrier gate** row: its panels, its counts by tier, and the
  panel's samples by superpopulation (AFR 986, AMR 549, CSA 782, EAS 816, EUR 771, MID 157, OCE 30
  on HGDP + 1000 Genomes), as a haplotype found only in an ancestry with few samples there can be
  missing from it. On by default for a population-level search of a genotyped dataset;
  `--no-prioritize-observed` turns it off, `--gate-min-expected` sets the `too rare to tell`
  threshold (default 3; 0 turns it off). A per-sample search, whose rows name their cis carriers,
  needs none; a dataset with the classic dictionaries alone has no phased store to read, and the
  search and the report say so. On the genome-wide population-level search of the README guide
  (HGDP + 1000 Genomes, NRG, 4 mismatches + 1 DNA + 1 RNA bulge, 198,812 rows) the gate took 29 s in
  the search (26 s and 1.6 GB on 24 threads alone) and gave, by each row's highest-CFD alignment, A
  4,153 (689 `one haplotype`, 1 `phase not known`, 2,574 `same score`, none `same score as the
  reference`), B 55,180, C1 40,231 (246 where 3 or more haplotypes were expected, 39,780 `too rare
  to tell`, 205 `indel in the target`, 173 of them of one variant) and C2 0, its reading of an indel
  over a variant's base (above) moving chr5:4507931 (+), whose 58 haplotypes carrying chr5:4507935
  T>A all hold chr5:4507932 CTTTCA>C, from B to `indel in the target`. The report's top-1000 by CFD
  and validation panel then hold no row whose highest-CFD alignment is C1, and its own table all
  40,231, while the panel's totals are the search's (198,812 sites, 1 perfect match, 91,275
  variant-created off-targets) and 43,264 rows are C1 at their highest-CRISPR-Bulge alignment. The
  integrated results are byte for byte those of the same search with `--no-prioritize-observed`
  (TRAC's search of chr22, measured so). Checked against all 8,182 phased haplotypes by a harness
  that rebuilds every alignment's window on each haplotype from the VCF, on 2.8.1's run of the same
  search (198,826 rows) with this release's gate (A 4,155, B 55,190, C1 40,232, C2 0 by each row's
  highest-CFD alignment, in 27 s on 24 threads, the integrated results unchanged): the only
  alignments left in tier A or B that list a combination no haplotype
  carries are the 2,574 of a `same score` state (2,328 at the fewest-mismatches alignment, none at
  the CRISPR-Bulge one, as on this release's run), which is what that state says; every other A or
  B alignment lists a combination a haplotype carries, and every C1 alignment that a haplotype does
  carry is one with an indel in the target (205 at the highest-CFD alignment, 187 at each other).
  The harness's stricter test (a haplotype that reproduces the alignment within its mismatches with
  a valid PAM) reaches 2,572 of the 2,574 (2,326 of the 2,328), and the per-sample run of the same
  search reports a row within three bases of every one of them, at the CFD the row shows. Covered by
  `PostProcess/test_haplotype_prioritizer.py`.
- **`--prioritize-observed` checks a sites-only dataset's rows against the phased HGDP + 1000
  Genomes genotypes, and `download --what genotype-oracle` installs them.** The `mega` panel has no
  genotypes, so its multi-variant rows could not be told apart. With `--prioritize-observed` (the
  web form's check box, offered for a sites-only panel once they are installed) the gate reads its
  rows in the phased HGDP + 1000 Genomes genotypes and indel genotypes (the genotype oracle), which
  an installed variant index of that panel already has (`20-NRR_3_hg38+hg38_HGDP1kGP`, or an
  archive of 2.8.1 such as `NRG_3_hg38+hg38_HGDP1kGP`), which
  `download --what genotype-oracle [--panel HGDP1kGP]` installs without the index (4 min and 28 GB
  on disk from the Hub), and which `CRISPRME_GENOTYPE_TIER` can name elsewhere. A variant the panel
  does not hold makes its row C2, kept in place, with its frequency bound (a SNP's frequency from
  the dataset's registry, an indel's from its indel frequencies, `AF_max` both). On chr22 of the
  mega panel (five guides, NRG, 4 + 1 + 1, 20,093 rows, the sites-only density guard on; the
  oracle the HGDP + 1000 Genomes chr22 store as this release builds it): A 150 (35 of them `same
  score`), B 4,341 (1,444 of a variant not in the panel), C1 706 (58 where 3 or more haplotypes
  were expected, 631 `too rare to tell`, 17 `indel in the target`, 14 of them of one variant), C2
  3,223 (1,827 within the bound, 1,396 below it), the integrated results byte for byte those of
  the search without the flag (the gate run as the search runs it, on that search's results).
  Without the oracle the search says so (a `WARNING` line on stdout), and the rows are checked
  against the frequency bound alone (below).
  Where the repository holds no phased indel genotypes (2.8.1's `lucapinello/crisprme-data`), the
  download says so in one line and installs the SNP genotypes, and an indel inside a target then
  takes no haplotype off.
  Covered by `PostProcess/test_haplotype_prioritizer.py` and
  `PostProcess/test_web_search_reuse.py`.

- **A window that spells 2^20 sequences or more is flagged hyperdense, whatever `CRISPRME_IUPAC_CAP`
  is.** A window's sequences are the product of the bases each letter of the variant genome stands
  for: 2 for a two-allele column (R, Y, S, W, K, M), 3 for a three-allele one (B, D, H, V), 4 for a
  four-allele one (`Q`), 1 for a base or an `N` (an assembly gap, which matches nothing). Such a
  window matches nearly any guide somewhere, as uninformative as a gap, yet the search reports it,
  as it reports any window it aligns within the mismatches and bulges asked for. It is listed in
  `<out>.high_variant_density_regions.bed`, read from its own letters (a window whose only variant
  letters are four-allele positions too), and the report's `High_complexity_region` column gives its
  count (`24 in window (2^24.0 sequences)`), as the integrated results'
  `High_variant_density_region` note does (`2^24.00 sequences`). The BED gains three columns, `bits`
  (log2 of the window's sequences), `four_allele` (how many four-allele positions it holds) and
  `greedy` (1 when a greedy worst-case alignment stands for the window, as in any
  population-level search, a sites-only dataset's among them), and its
  `n_variants` counts every variant column of the window, a four-allele one too. Only where one
  stands for the window does its note say that a greedy worst-case alignment is reported there:
  within a cap raised to its bits, or with `CRISPRME_IUPAC_CAP=-1`, a `--per-sample` search
  enumerates a hyperdense window's combinations as any other's, and its rows read as in 2.8.1
  (`N cis carriers`). The report's inputs card says how many rows lie in such a window, and
  `complete-search` says per chromosome how many windows were dense (over `CRISPRME_IUPAC_CAP`) and
  how many hyperdense (stdout, `log_verbose.txt`). Among the indexable NRG windows of chr22, the
  reference genome has none, the variant genome of HGDP + 1000 Genomes published with CRISPRitz
  2.9.1 has 1,763 (the worst 2^23.00), and the one CRISPRitz 2.10.0 writes from the same VCF, every
  allele coded, 5,103 (the worst 2^44.75, at chr22:22,881,189 in the IGL locus). On the published
  index, the README guide's search of chr22 lists 565 dense windows, 381 of them hyperdense (the
  worst 2^24.00; each aligned with 2 to 4 columns that do not admit the guide's base), and 164 of
  the population-level report's 2,197 rows lie in one (1 of the per-sample report's 1,570). The
  threshold is one constant, `window_density.HYPERDENSE_BITS`; see
  [`METHODS.md` §5](METHODS.md#5-search-space-control-for-high-variant-density-regions).
- **A row whose window holds a four-allele position says so.** Where the reference base and three
  ALTs cover A, C, G and T, the variant genome writes `Q`, which matches any base (`N` stays an
  assembly gap). The post-analysis lists the four-allele positions of the windows the search
  reported in `<out>.four_allele_positions.bed` (0-based; written when there is one) and says how
  many on stdout; `High_variant_density_region` names those in a row's window
  (`four_allele_positions=<chrom>:<position>`, 1-based), the report's `High_complexity_region`
  column reads `1 four-allele position`, and its inputs card says how many rows have one. A
  four-allele position alone makes no window dense to the report.
- **`complete-search --max-degeneracy K`, off by default: a reported SNP row rests on at most K
  ambiguous columns unless its carriers hold its variants together on one phased haplotype.** An
  ambiguous column a row rests on is one of the variant genome where the reference base would be a
  mismatch, or break the PAM, and the row's allele fits. Few alignments resting on two or more are
  carried by anyone: on chr22 of HGDP + 1000 Genomes (the published variant genome; five guides,
  NRG, 4 mismatches + 1 DNA + 1 RNA bulge) a real phased haplotype carries 96.8% of the alignments
  resting on one, 5.6% of those resting on two, 1.1% on three and 0.02% on four or more. With the
  cap, a worst-case alignment (population-level, or a dense window's greedy one) is cut back to the
  strongest within it (a valid PAM first, then the fewest mismatches or the highest CFD), and any
  other row resting on more is left out, unless its carriers hold its variants together that way (a
  CONFIRMED observed haplotype, or a phased dictionary's combination). The reference row keeps the
  locus where the reference alignment is within the search's limits; a site that only such
  alignments reach goes. `complete-search` says per chromosome how many alignments were cut back and
  how many rows left out, writes the cap to `Params.txt` (`Max_degeneracy`), and the report's search
  criteria state it. An indel row is resolved per carrier haplotype, as before, and is not cut. On
  chr22 of the published index, the README guide's population-level search with `--max-degeneracy 1`
  cut 20,918 worst-case alignments back and reports 1,572 rows instead of 2,197, every SNP variant
  row then resting on at most one column (of the 1,257 such rows without it, 681 rested on two or
  more): 625 sites go, those only such alignments reach (9 more move by 1 or 2 nt, to where their
  cut-back alignment starts), the rows lying in a dense window fall from 281 to 2, and 47 to 49 of
  the 100 sites with the highest CFD leave the top 100, as the ties at the 100th CFD fall (the
  second and third, CFD 0.299 at chr22:22358032 in IGL and 0.275 at chr22:49464611, rest on 11 and 2
  columns). The per-sample search changes no row: its multi-variant rows are CONFIRMED haplotypes.
  On the index CRISPRitz 2.10.0 builds from the same VCF (every allele coded), the per-sample
  search with K from 1 to 4 withholds one row (chr22:22,881,183 (−), CFD 0.002, a PUTATIVE
  alignment of one carrier) and saves no time, the cap acting after the genotypes are read; in a
  population-level search a K below 4 leaves out off-targets real people carry (IGH's CONFIRMED
  per-sample rows rest on up to 4 columns: 103 lost at K = 1, none at K = 4), so use K >= 4 there
  (the K-skip entry under Added; METHODS.md §5).

- **A dedicated index serves the PAMs its own holds.** An `NRR` index stores every site of `NGG`,
  `NAG`, `NGA`, `NAA` and `NRG`, an `NRG` index every site of `NGG` and `NAG`, as concrete bases in
  their stored flank; under `--prune-pam` the engine writes out only those of the search's PAM, at
  leaf time, as it does an all-`N` index's. A search takes such an index after its PAM's own and
  before a PAM-less one (of two, the narrower PAM: `NRG` before `NRR` for `NGG`), and only for a
  PAM on the side of the guide it was built for. It was refused with `--index-path`, and a search
  without it built an index of its PAM (20 to 35 minutes for hg38; a variant search stopped). One
  rule, `index_fit.pam_serves` and the search script's `_pam_holds`, in the search script,
  `crisprme.py`, `unfinished_marks` and the web form. Through the real engine (the release gate's
  `test/index_flex/check_index_flex.py`): `NGG` from an `NRG` or an `NRR` index, and `NRG` from an
  `NRR` index, give the same results as a dedicated index of the PAM. On chr22 with HGDP + 1000
  Genomes (two guides, 4 mismatches + 1 + 1 bulge, per-sample, 16 threads), an `NGG` search that
  the `NRR` index alone served, pruned by itself, wrote the same 2,023 rows, byte for byte, as one
  of the dedicated `NGG` index, in 397 s against 295 s, at 9.6 GB peak memory against 2.6 GB
  (CRISPRitz 2.9.1); with CRISPRitz 2.10.0 both wrote those rows again.
- **A search prunes by itself.** When no installed index serves a search unpruned and one serves it
  pruned (a dedicated index of a PAM that holds the search's, or an all-`N` one wider than the PAM),
  the search prunes, as if `--prune-pam` was given, and says so first, naming the index that needs
  it: from the command line on the console (`NOTE [complete-search]: no installed variant index of
  hg38+hg38_HGDP1kGP serves PAM NGG unpruned, and 20-NRR_3_hg38+hg38_HGDP1kGP (...) serves it pruned
  to it at leaf time: searching with --prune-pam, as if it was given. A dedicated NGG variant index
  is searched faster: ...`; in a library of the PAM's own variant index and another PAM's
  reference index, `no installed reference index of hg38`), from the web, which has no console, in
  the search's `log_verbose.txt` (`NOTE: no installed ...`). The web form, which never passes the
  flag, gets the same: the search script decides it for the search it runs, and the form's bulge
  cap and PAM list count those indexes. Of an all-`N` index wider than the PAM that it reads so, a
  web search also says in its log what such a flank cannot index at a contig's ends, and warns of
  one built before CRISPRitz 2.9.1, as complete-search says both on its console and in `.Params.txt`
  (one text, `prune_flank.wider_flank_notes`; the web search's warning names Settings beside
  `build-index-only`). Before, a search that only a K = 8 index served stopped for want of a variant
  index (or, for the reference index, built one), and said to pass the flag. Where an index serves
  the search unpruned, as an all-`N` one of the PAM's width does, nothing changes. On chr22 with
  HGDP + 1000 Genomes (CRISPRitz 2.10.0), an `NGG` search whose variant index was `NGG`'s own and
  whose reference index only the `NRR` one, under its older name or as `20-NRR_3_hg38` with no
  `.pam_build`, said `no installed reference index of hg38`, and wrote the same 2,023 rows, byte for
  byte, as the dedicated `NGG` indexes. On chr22 with HGDP + 1000 Genomes and the `NRR` indexes
  alone (CRISPRitz 2.9.1), an `NGG` search with one bulge of each type said that it pruned by itself
  on the console from the command line, and wrote nothing of it in its `log_verbose.txt`; the same
  search sent with the web form's Submit (`change_url`) said it in its `log_verbose.txt`. Both
  recorded `Prune_pam auto` and wrote the same 2,023 rows, byte for byte, with nothing on stderr. On
  a 30 kb genome whose `20-NNNN_2_gn` was built before an N run was put into it, an `NGG` search
  from the web form says in its log what the 4-nt flank does not index and that the index was built
  before CRISPRitz 2.9.1, and from the web form of the code before, only that it pruned. Covered by
  `PostProcess/test_defaults_and_index_flex.py` and `test_prune_flank.py`.
- **The run and its report name the index that served the search.** `.Params.txt`'s `Genome_idx`
  says what the search asked for, which another index may serve (`NGG_2_hg38` served by
  `NNNNNNNN_3_hg38`), or none at all. The search script now records the indexes it took,
  in `.indexes_searched.txt` in the result folder, beside the parameters (which the web compares
  byte for byte to reuse an earlier job, so they stay as the request wrote them): `Reference_index`
  and `Variant_index:<dataset>`, each with its library, the PAM it was built for and its side of
  the guide, the guide length its trees were built for, its bulges and how the search narrows it
  to the search's PAM, the variant one with its INDELS index, or `none` for a search with no
  bulges, which scans the genome (and the variant genome, where it is here whole: the record then
  names neither index, whatever is installed, only the INDELS index the indel search reads); and
  `Prune_pam auto` for a search that pruned by itself, whichever decided it — complete-search,
  which tells the search script that it took the flag (it records `Prune_pam`, `auto` or `given`,
  in the parameters too), or the script, for a web search. The report's
  summary shows them, and its zip bundles the record as `indexes_searched.txt`; a run of an
  earlier release has none. On chr22 with HGDP + 1000 Genomes, an `NGG` search of the `NRR`
  indexes with 1 + 1 bulge and no flag records both index lines, each `pruned to NGG at leaf
  time (--prune-pam)`, and `Prune_pam auto` with them, which only a web search wrote before.
- **The web form's PAM picker for a PAM-less index** (`docs/DYNAMIC_PAM_INDEX_COMPAT.md` §8). When
  an all-`N` index is installed for the genome (or the dataset) selected, the form says what it
  serves (any PAM of its guide length on its side, up to its flank) and offers the PAMs of common
  nucleases it serves (SpCas9 NRR, recommended for IND, then NRG and NGG, SpG, SpRY, VQR, VRER,
  xCas9, ...), those it does not serve disabled with the reason, and a field for a PAM of one's own,
  checked when the field is left. "Use this PAM" writes that PAM's file into `PAMs/` and selects it;
  the search prunes the index to it by itself. Only a PAM the index serves, and a nuclease of the
  table, is written. A server online writes nothing into the data folder, as its Settings page does
  not: there the picker selects the PAM file installed for the PAM, whatever its name, offers only
  the nucleases whose PAM file is installed, and says that it adds none for any other. Covered by
  `PostProcess/test_defaults_and_index_flex.py` and `PostProcess/test_web_bulge_notes.py` (in the
  image).
- **`scripts/check_indel_rows.py`: an independent check of the indel path on real data.**
  `validate-test` compares only the engine's **sites** — (chromosome, start, strand) — on
  the reference and on the **SNV-only** 1000 Genomes chr22 genome, so an indel row's
  coordinate, its aligned spacer/target strings, its REF/ALT text, its variants, its
  carriers and the whole alternative-alignments table were never checked against an
  independent truth on real data, and the synthetic SNP+indel oracle checks them only on a
  planted synthetic chromosome. Neither could catch the two defects behind the 2.8.0 row
  reported at chr22:22322768 (a phantom ALT pairing an insertion's only carrier with SNP
  alleles other individuals carry, fixed in 2.8.1; and a row whose first aligned base is
  one an insertion adds taking that base's place on the haplotype as its coordinate, fixed
  below).
  - It imports only Python's standard library and **no code of CRISPRme's variant or indel
    machinery, and copies none**: a unit test compares its code lines with those of every
    Python file of the repository's tree, in every folder (158 files: PostProcess and its
    `supportFunctions` and `fixtures`, `scripts`, `seq_script`, `pages`, the oracle and
    benchmark scripts of `test/`, the paper's scripts, `crisprme.py`), the unit tests aside,
    and no run of four is the same (a run of imports aside; its rule for a line of several
    ALTs had been `site_alleles`' narrowing loop copied line for line, which a test of
    function names let through, and is now written from METHODS' text). Its inputs are what
    a user has — the reference FASTA, the VCF(s) the search read (its own BGZF + tabix
    reader; without a `.tbi` it indexes each
    VCF once in memory, writing nothing), the samples list (`--samples`, the samplesID files
    the search read; by default the run's `.sampleID.txt`, else every VCF sample), the
    guide (`--guide`, required: the table's own column is never trusted), the PAM file, the
    search budget and the result folder; the CFD tables in `PostProcess/` are read as data.
    It writes each sample's haplotypes itself from the VCF 4.x definition of a record
    (every SNV, MNV and indel of a slot), keeps its own map from haplotype bases to
    reference coordinates and aligns with its own exhaustive dynamic-programming aligner. A
    row's variants are read with REF and ALT in upper case, as every record, as VCF 4.x reads
    them (HPRC chr22, normalised as CRISPRme builds it, holds 1,546 indel records in lower case
    in v2.0 of the HPRC graph, 2.8.1's input, and 956 in v2.1, 2.10.0's; a release before this
    one names them as written and this one in upper case: Fixed).
  - **The truth is the VCF.** A slot holds a row's target when it reads the target's bases
    from the row's start through the row's record: each base the record puts in the target
    at its place, and the base after them, its SNP alts in the stretch read the row's named
    SNPs and no other (a row names the SNP alts its haplotypes hold in its target, METHODS
    section 4: in a repeat, a slot can read a row's bases at an insertion's anchor from
    another base the insertion adds through an SNP the row does not name, which is another
    row's target: at chr22:26,153,539 (+) of VEGFA site 3, on 1000 Genomes chr22 at 4
    mismatches, 2 DNA and 2 RNA bulges, per sample, the 18 carriers whose haplotype also holds
    26,153,549 T>G read the target from the 1st base G>GGGTGGT adds, and CRISPRme lists them on
    the row that names that SNP too, not on the row of G>GGGTGGT and 26,153,546 C>T alone). A
    listed carrier whose own target holds a second indel and not a SNP the row names, pushed out
    of it, which CRISPRme's reading of a second indel keeps (a known limit of 2.10.0, METHODS
    "Known limits of 2.10.0"), is so counted as `limit-two-indels`, not passed: NA20515 on
    chr22:50,299,296 (+) of VEGFA site 1 in the seven-guide search at 2 DNA and 2 RNA bulges, and
    the release gate's genome-wide checks count 9,059 listings of the class for the three
    repeat-rich guides per sample, 2,972 of them on one alternative alignment of VEGFA site 3 at
    chr2:2,873,200 (+), and 3 for the README guide (METHODS section 10). Two
    alleles of one slot whose REF spans meet give
    no sequence; where every allele that meets the record's REF is one METHODS section 4
    reads the slot without (another allele at the record's own position, an allele only on
    bases it deletes or replaces, an MNV, an indel at another position that changes none of
    the reference bases the target covers: the record's whole REF and the target's flank
    bases) the slot is read without them, and a listed carrier must hold the target there
    (`overlap-reading-agrees`, a note, when it does); any other overlap of the record (an
    indel at another position that changes one of those bases, which METHODS takes off
    whatever its bases, or a SNP at another position) leaves the slot no reading. The release
    gate's run of the check on HPRC v2.1 genome-wide (the README guide at 4 mismatches and 1
    DNA and 1 RNA bulge, per sample and population-level) failed 213 and 69 lines, at 27 and
    23 sites (chromosome, start, strand), of 40 complex records at 11 positions (REF or ALT
    of 464 bases to 95 kb), on a sentence of METHODS section 4 that took every such indel
    off the target's rows "whatever its bases", where CRISPRme takes one off only when it
    changes those bases (`analisi_indels_NNN._other_indels`, `indel_snp_cis.changes_span`):
    the slots held an insertion or deletion anchored on the complex record's last REF base,
    or a repeat's deletion left-aligned onto its last bases, and each listed carrier's
    haplotype, rebuilt from the VCF, holds its row's target at its start, 111 bases to 76 kb
    from the overlap.
    METHODS now says what CRISPRme does, and the check reads such a slot by it, but in one case:
    a second record that puts bases of its own inside the record's deleted or replaced bases (a
    complex record such as TCC>G there), which CRISPRme counts as bases added inside the record's
    REF and so takes off, as METHODS section 4 says, and which the check reads the slot without,
    counting what differs as `limit-overlapping-records` (HPRC v2.1's VCFs hold 31 such pairs of
    records on one phased slot, 249 slots; which reading is right is for 2.10.1). Two other
    alleles of the slot that overlap
    each other are tried on every reading that can change what it says of the target. A slot
    with no reading gives no truth, so METHODS' rules are the only model there: a listed
    carrier they take off the target for a documented cause fails (`carrier-off-by-rule`),
    any other is counted. Where a call touching the target has unknown phase (unphased, a
    missing allele, or fewer copies than the record's call), or the record's slot holds two
    SNV ALTs of one position that the search's stores both read (every allele coded: no
    sequence, and CRISPRme resolves such a carrier PUTATIVE: Fixed), what the record's
    known slot says comes first, and otherwise the truth is METHODS section 4's PUTATIVE rule: the
    strongest target the sample's own alleles allow on the row's alignment — the guide's
    base wherever it carries it and the alignment pairs the position with a guide base;
    elsewhere (a DNA bulge included), and at the PAM jointly, the alleles that maximize the
    alignment's CFD (a CFD tie left open); a search that scores no CFD (a 5′ PAM, or a guide
    or PAM not 20 and 3 nt long) the reference base where the alleles and the motif allow
    it, else the first of A, C, G, T they allow —, never an allele it does not carry, its
    copies counted against the record's call. The rule chooses only at the fake-indel
    window's code columns, the target's reference bases off the record's own REF span: the
    window writes the ALT verbatim, the anchor included, so a SNV at the record's position
    is never a choice. The records are those the search read: CRISPRitz's enricher skips
    every VCF line whose FILTER is neither `PASS` nor `.` (no such line is in the enriched
    genome, its dictionaries and stores, the indel log or the fake-indel windows), and so,
    from this release, does the phased indel store the carrier resolution reads (Fixed,
    below); a store written before kept every indel whatever its FILTER (a second or
    overlapping indel took a carrier off a target, and a SNP row dropped a carrier for an
    indel of its slot), and a search that reads one says so in its log. So a genotyped
    dataset's line outside `PASS` and `.` is read as the reference, but for its indels where
    the run read a store written before 2.10.0, which stay on their carriers' haplotypes;
    either way no record of the search holds it (a row naming one fails, `variant-filtered`;
    completeness demands none of their targets, `limit-filtered-record`); a sites-only
    dataset's keeps its SNVs for its SNP rows (2.8.1's `hg38_mega` index holds them: its
    registry holds all 78,116 of chr22 outside `PASS`, and its SNP rows name some; the rebuild
    of 2.10.0 holds those that pass), a SNP row through one being a row CRISPRme may write or
    not, while its fake-indel windows code its `PASS` SNVs only, every allele of a split site on
    a genome CRISPRitz 2.10.0 built and the last record's on one of 2.9.1 or earlier (as
    CRISPRitz's overlay does: a carrier-less row naming another fails, `variant-filtered`, as
    does one naming an SNV of another dataset, `variant-not-in-dataset`), and it drops its
    indels and MNVs (`hg38_mega`'s indel log holds exactly its `PASS` indels).
    CRISPRme's documented reading of a carrier (METHODS section 4 and the
    2.8.1 Known limits: one indel per window, resolved with each carrier's own SNP alleles;
    a second indel read from either end of the target through the indel; the phasing
    artefact and the complex allele; MNVs and untied multi-ALT alts resolved PUTATIVE (an
    alt's number the one every carrier of it holds, less those the position's other alts of
    one character of a line of several ALTs settle, a `*` among them, an indel's ALT not, an
    alt whose carriers hold only 0 and 1 settling none), and from this release a slot
    holding two ALTs of one position; on a genome of CRISPRitz 2.9.1 or earlier only the
    last record of a split multi-allelic SNP site searched, an earlier record of the same
    REF>ALT too, whose carriers its dictionary lost, and every line before a last line of a
    `*` alone, whose entry 2.9.1's dictionary kept while its genome kept the earlier lines'
    code; on one of 2.10.0 every allele, two listings of one SNV REF>ALT at a position one
    allele, on a line of several ALTs too, their calls merged by the rule CRISPRitz's own
    documentation gives its enricher) is re-implemented from that text and only classifies
    a disagreement: a documented limit (non-gating, listed with its cause, a PUTATIVE tie
    included) or a failure. Two lines of one indel REF>ALT at a position are one allele on
    every release, in one case or in two, their calls merged by that rule (as 2.10.0 reads
    them: Fixed).
  - **Releases**: where CRISPRme's and CRISPRitz's releases read the data otherwise, the
    check reads which one made the run from the run's own records and prints the reading
    it took on stderr (`read as a run of CRISPRme 2.10.0 or later (<dataset> on <chrom>: every
    allele, store of PASS and '.', INDELS format 2, fake-indel windows 30/30)` on an index
    this release built). A run of 2.10.0 writes `.indexes_searched.txt`
    (and `.carrier_gate.json`); one without them is an earlier CRISPRme's (CRISPRitz 2.9.1
    or earlier: index format 1, the last record of a split site, a store of every FILTER).
    The check reads each index where that record puts it or, where that path is not on the
    machine that checks (a search run in Docker records the library where the install was
    mounted, `/DATA/genome_library`), in the library the record names as it is there: the
    run's `--index-path` library where the record names its reference index there (a search
    with `--index-path` reads that one there alone, and a variant index there first), else
    its `genome_library`, each in the run's working directory on that machine (an absolute
    `--index-path` at its place under the folder the run's log names its results folder
    in). It never reads an index of that name in another library, which may be another
    build's; a run whose records do not say where the library is, is refused where it
    matters. A search with no bulges records no reference index, so the path it records for
    its variant index, and the run's log, tell which of the run's two libraries that path
    names. It records the variant index it searched unless its variant genome is whole in
    its working directory (an install of the index alone holds none): then it scans that
    genome and records no variant index (`none`), and its INDELS index is read in
    `genome_library` where the search had no other library (no `--index-path`, or
    `genome_library` itself), else in the `--index-path` library where that holds the
    variant index of its name. Where that library holds none on the machine that checks, or
    is not on it, none is read: the search read the INDELS index there if that library held
    one when it ran, else in `genome_library`, and nothing the run records says which (a
    library bind-mounted inside the container's working directory leaves an empty folder on
    the host). The check says on stderr where it read an index the run recorded elsewhere.
    Of a run of 2.10.0, the variant genome codes every allele where its variant index's
    `.bin` headers flag Q, or its enriched genome in the working directory codes an earlier
    record's ALT at a split site, and the last record's where that index is of format 1, or
    the enriched genome holds the last ALT alone, or an index of format 2 flags no Q while
    the VCF has a position of four bases (a line whose ALT is a `*` is no record of such a
    site); the INDELS index's format is its `.bin` files', else the log's format-1 NOTE of
    it; the store applies the FILTER rule but where the log notes a store written before. A
    run whose records do not tell, where its data makes it matter (a split SNP site, two or
    more lines of an SNV ALT at one position, a line of several ALTs among them, or such a
    line before a last line of a `*` alone; a target of
    the guide, PAM and budget that can lie at a fake-indel window's edge; a
    genotyped VCF with an indel record of another FILTER and no log), is refused (exit 2),
    as is a run of every allele whose VCF holds, near what it checks, two lines that each
    list several ALTs at one position, where the run's dictionary keeps their raw numbers or
    has no dictionary to tell (their allele numbers are not told apart, METHODS section 4).
    CRISPRitz 2.10.0 writes each ALT's dictionary entry of such a line in split form (its own
    ALT `1`, every other allele `0`), and the check reads the run's own dictionary
    (`Dictionaries/dictionaries_<dataset>/my_dict_<chrom>.json[.gz]`): where it is in split
    form at the position (no allele number above 1) and the run tells that every allele is
    coded (Q flagged in its variant index, or an earlier record's ALT at a split SNP site coded
    in its enriched genome: above), every alt is tied to its own `1` and the position is
    checked as any other, two lines of several ALTs at one position included (through the real
    CLI, synthetic worlds of two such lines at one position are checked, 0 gating findings in
    both modes, on Tier-1 and classic installs alike; in a world of a line of several ALTs
    beside a split record every carrier is exact, where the raw numbers leave 12
    `limit-snp-row-unphased` findings). Where the run does not tell, a line of several ALTs
    alone at its position is read with its raw numbers, an alt they cannot tie PUTATIVE, as
    METHODS section 4 reads it (counted, not failed). Refused too is a run whose VCF holds there
    an SNV whose ALT is written in lower case on a
    variant genome that does not code it (CRISPRitz 2.9.1 and earlier: an index of format 1,
    or the run of an earlier CRISPRme; or a run whose enriched genome does not code it, an
    engine before CRISPRitz 2.10.0's case rule), while its dictionary lists the carriers (read
    in upper case, the check demanded targets the search cannot find), or whose run does not
    tell (on an index of CRISPRitz 2.10.0, which reads REF and ALT in upper case and codes it,
    such an SNV is checked as any: see the entry on lower case under Changed), the check
    stopping at the first work unit that meets such a position;
    and so is a run made with the SNP+indel co-occurrence off
    (`CRISPRME_INDEL_SNP=0`, which a search of this release notes in its `log_verbose.txt`):
    every SNP code of its fake-indel genomes reads as the reference, so its indel rows name
    no SNP and list every carrier of their indel, none of the per-carrier resolution the
    check models (an earlier version of the check, which read such a run as a default one, gave
    166 and 77 gating findings on the SNP+indel oracle's world searched so, per sample and
    population-level), and so is one
    that read a genotyped dataset's indels with no phased indel store, where the VCF holds
    indels (an index built with `CRISPRME_INDEL_SNP=0`, or a store whose compile failed;
    a search of this release notes it in its `log_verbose.txt`, `NOTE [indel-snp]: no
    phased indel genotype store of <dataset> on <chrom>`): each indel's carriers are then
    its indel log's, their slot unknown, not the store's phased reading the check models
    (a synthetic world of a deletion on two lines, its store removed: 43 gating findings per
    sample and 6 population-level, every one that reading). Only the log says
    either, so a run of this release whose `log_verbose.txt` is gone is refused where a VCF
    given holds indel or MNV records whose FILTER passes (the check read it as a default run
    that read its store: the same world, store removed, without its log, gave the 43
    findings); a run of an earlier release records neither, and is read as before. An index keeps
    a target's site, its PAM and the guide's length of bases from it, not its alignment, so
    a target is read by its site: one that runs past its fake-indel window (the reference
    bases before the record's first REF base and after its last that the run's indel log
    records: 30 and 30 on an enrichment of CRISPRitz 2.10.0, 25 and 27 on one of 2.9.1; else
    its INDELS index's record, else 25/27 for an index of format 1, a run of 2.10.0 that
    says none refused where its VCF has indel records), or whose site's guide region does
    (an RNA-bulged target at the window's first base), is held by no index, and its carriers
    are counted (`limit-window-reach`), as are, on an INDELS index of format 1, those of a
    target whose site's guide region ends within the budget of the window's edge
    (`limit-window-edge`), which an index of format 2 holds. A cluster reached only
    through a SNP row over the run's `--max-degeneracy` is `limit-max-degeneracy`; the
    carrier gate changes nothing the check reads.
  - **Soundness**: every indel/MNV row block of the integrated results (the three blocks)
    and of the alternative alignments must be labelled ALT, name one indel-path record (and
    SNPs), all records of the VCF the search read; have an aligned spacer that is the guide
    with its PAM, counts and a bulge type that recount, no gap in the PAM, a PAM the search
    matched and a REF
    text read from its start; and have a target that is the reference with exactly its named
    variants, read from its start under the placement convention below, holding a base of
    its record. Each listed carrier must be a sample of the panel and hold the target on a
    haplotype at that start with every named variant, or (phase unknown) be listed for its
    strongest target; each carrier whose haplotype holds it, or whose strongest it is, must
    be listed (the merge never moves a carrier off its sequence's row). An ALT-origin block
    that names no variant is reported. A sites-only dataset's rows list no carrier: a row
    that lists none for a record a sites-only VCF holds is checked but for its carriers
    (`limit-no-genotypes`), each record deciding for itself, so that beside a genotyped
    dataset (the default index with `hg38_mega`) the genotyped dataset's rows are checked
    in full. A row naming an earlier SNP record of a split site is a note
    (`variant-shadowed`).
  - **Completeness** (the real-data brute force): for every indel and MNV record in the
    region, each carrier's known slots around it are written with their known alleles (a
    target touching a call of unknown phase is demanded as the carrier's strongest),
    identical sequences aligned once, and every in-budget alignment on both strands with the
    PAM that holds a base the record changes (for a pure deletion, the bases on both sides
    of it) must be reported for that sample **by rows no worse than its best alignment** by
    the merge's own sort keys (`--sorting-criteria`, then the CFD at three decimals): rows
    that list the sample with exactly that target and variants whose fold groups (one per
    carrier set) are together no worse, or rows of its site and strand naming the same
    variants with the target's own carrier sets that are together no worse. A PUTATIVE
    co-carrier listed on some of the target's alignments only splits them between two
    carrier sets (METHODS section 4), the alignment of the fewest edits in one and that of
    the highest CFD in the other, so the groups are judged together (judged one at a time, a
    sample whose both alignments are reported would fail, `missing-best-alignment`).
    The site is the cluster position on the haplotype carrying the record (the Cluster
    Position plus the rank of the row's first base among the bases an insertion adds, as
    the merge compares rows that start inside one insertion). A target that needs a second
    indel-path record is demanded exactly where CRISPRme's reading of the slot keeps the
    carrier, the two-indel limit otherwise; one an overlap zone of the slot changes on some
    reading and not on another is counted, not demanded. A run that writes no alternative
    alignments (`.alt_mode` = `no-alt-alignments`: by default a population-level run, as
    the chr22 self-test's) keeps one row per merge cluster: the target's cluster — the
    integrated row with a block within `--merge` bp of its Cluster Position, or of one the
    rows CRISPRme can write chain to it: its reference and SNP rows (in the mode the run
    ran, its `.search_mode`), the targets some carrier of an indel-path record holds, and a
    sites-only dataset's worst case of each alignment of its window (the record's ALT
    written verbatim, a SNV coded only off its REF span; a record a genotyped and a
    sites-only dataset both hold gives the rows of both) — must hold a row no worse than the
    target in both blocks. Rows CRISPRme may write or not, which no documented rule settles
    (the one-record reading of an overlap METHODS does not cover, a target an overlap zone
    changes, a target of a slot read without its overlap that touches a call of unknown
    phase, a target through an SNV its stores read otherwise, a per-sample run's capped
    windows' greedy rows, a per-sample SNP target of a slot that also holds an indel
    touching it), are followed only where the rows it writes reach no row as good as the
    target: a cluster reached only through them is counted under their cause's class,
    neither passed nor failed. Records only sites-only VCFs hold are counted, one
    `limit-no-genotypes` line per chromosome, and those whose FILTER the search skips, one
    `limit-filtered-record` line.
  - **The SNP-row report** (`--snp-rows report`, per-sample runs, report-only): the same
    checks of a SNP row's strings, target and named variants (each must lie in the target),
    its listed carriers and the phased carriers a SNP row of its site leaves out, each read
    as METHODS section 4 reads a SNP row's carriers: an individual with an SNV call of
    unknown phase in the target, or with an alt of a line of several ALTs whose number the
    genotypes cannot tie, is listed for every non-empty subset of its variants there
    (`limit-snp-row-unphased`; such an alt's carrier was `carrier-without-target`); the
    merge joins the carriers of a site's SNP rows of one
    variant list (its key for a SNP row holds no alignment), so a carrier may be listed for
    another alignment of the site its slot holds; and since 2.10.0 a carrier whose slot of
    the row's SNPs holds an indel of the phased store that changes the target is dropped,
    unless its own bases still read the target, from the first base on or up to the last,
    through the row's SNPs (or that indel's call cannot be tied to the slot, or it sits at a
    named SNP's position), and one whose bases cannot be read leaves the row: listing a
    carrier the rule drops is reported (`snp-row-indel-carrier`), an MNV the store does not
    hold is `limit-snp-row-mnv`. Population-level SNP rows, and a sites-only dataset's, are
    worst-case unions, out of scope.
  - **Not checked**: the `CFD_score_REF`/`_ALT`, `CFD_risk_score` and CRISPR-Bulge columns
    and which row the CRISPR-Bulge block keeps, `Variant_info_spacer+PAM`, `PAM_creation`,
    the seed counts, `Variant_MAF`, `Variant_rsID`, `Other_motifs`, `Not_found_in_REF` and
    the annotations; a row's own `CFD_score` is not compared with its alignment (the merge
    checks recompute it from the row's aligned strings); nor whether an alternative
    alignment is one the merge should have folded into a better one of the same target (a
    redundant fold). So a variant numbered at the wrong place in `Variant_info_spacer+PAM`,
    or a redundant alternative alignment, passes the check: the unit tests and the SNP+indel
    oracle's planted sites check them (a known limit, METHODS "Known limits of 2.10.0").
  - **Classes**: gating ones name the defect (`start-not-on-variant-sequence`,
    `target-not-on-variant-sequence`, `ref-text-mismatch`, `carrier-without-target`,
    `variant-missing`, `carrier-not-strongest`, `carrier-missing`, `carrier-not-in-panel`,
    `carrier-off-by-rule`, `missing-row`, `missing-putative-row`, `missing-best-alignment`,
    `missing-locus`, `origin-not-alt`, `alt-without-variant`, `row-unreadable`,
    `row-not-checked`, `variant-filtered`, `variant-not-in-dataset`, ...); non-gating ones,
    each listed with its samples, are CRISPRme's documented limits (`limit-last-alt-wins`,
    `limit-two-indels`, `limit-putative-carrier`, `limit-indel-row-mnv`,
    `limit-overlapping-records`, `limit-capped-window`, `limit-contig-end`, `limit-n-bases`,
    `limit-no-genotypes`, `limit-filtered-record`, `limit-window-reach`, `limit-window-edge`,
    `limit-max-degeneracy`, `limit-density-guard`, `limit-insertion-site`, and in the SNP-row
    report `limit-snp-row-mnv` and `limit-snp-row-unphased`), the notes
    `variant-shadowed`, `overlap-reading-agrees` and
    `guide-not-given`, the SNP-row report's own findings (report-only: its
    `snp-row-indel-carrier` and the classes above), and five coverage gaps of the checker
    itself, not CRISPRme limits (`coverage-overlap-cap`, `coverage-putative-cap`,
    `coverage-chain-limit`, `coverage-snp-row-indel`, `coverage-unindexed-long-ref`).
  - Output: a TSV of every finding with its class, gating flag and evidence, a per-class
    summary, exit 1 on any gating finding, exit 2 on a usage error or a configuration it
    does not model (nothing is checked then): two genotyped datasets that share samples, and
    inputs other than the search's where the run's own record of them says so — its
    `.Params.txt` budget, PAM and variant datasets (`Genome_idx`; a search without bulges
    records `Genome_idx None` whatever it searched, and its datasets are then its `--vcf`
    list's lines, read in its working directory), a guide its `.guides.txt` does not hold, a
    `--samples` other than its `.sampleID.txt`, an `--analysis` other than its
    `.search_mode` —, a run whose own records contradict each other, a search of a
    genotyped dataset without its genotype store that says so (below), a run made with the
    SNP+indel co-occurrence off, one whose records do not say how its release read the data
    where that matters (Releases, above), and one that does
    not record what the check needs (whether it wrote alternative alignments
    and, where it wrote none, its mode; `--analysis` can give it). `--chrom` / `--region`,
    `--jobs N`, `--known` (findings already reported upstream turn non-gating, and a listed
    one that stops showing is reported). It models a search that read each genotyped dataset's
    genotypes (its genotype store, or classic dictionaries): an install without them
    (`download --what index --no-genotypes`) lists every carrier of an indel on a SNP+indel
    row. Such a search records it — its `log_verbose.txt` holds the SNP post-analysis's
    `Registry-only install for <chrom>` line for the dataset (`hg38_mega`'s aggregate
    registry's, marked so, is not counted), and a `--per-sample` one writes `.search_mode`
    population-level beside `--per-sample` — and given a genotyped VCF the check refuses
    the run; without that line (no `log_verbose.txt`, or a dataset its SNP post-analysis
    never read), a run made with `--population-level` or no mode flag records nothing else
    that tells it apart, and is not to be checked.
  - Measured on this release itself (its code over the 2.8.1 image with CRISPRitz 2.10.0,
    every index built by `build-index-only` with it, of format 2, on fake-indel windows of
    30/30, each search from a clean environment), chr22 of HGDP + 1000 Genomes (4,091
    samples), the README guide, NRG, 4
    mismatches + 1 + 1: soundness and completeness pass in both modes (both, with the
    per-sample run's SNP-row report, about 2.5 min with `--jobs 16`; limits: 8 two-indel
    targets, 4 records with overlapping alleles and the checker's coverage gap for one
    carrier's slot near two records; no split-site target, every allele being coded). So do
    NRR and the TRAC guide per sample (19 and 20 two-indel targets, 8 overlapping records
    each), SaCas9's `CACTTTGGGAGGCCGAGGCGG` with `NNGRRT` per sample at 2 mismatches without
    bulges (the 2,103 targets that start at the first base of a window of 25/27 reported)
    and at 4 + 1 + 1 (the targets of the 16 records whose carriers held a target past a
    window of 25/27, `limit-window-reach`, 2,121 carrier listings, reported), three
    repeat-rich guides (VEGFA site 3,
    EMX1, VEGFA site 1) in both modes, HPRC chr22 (9,125 MNVs, 4.5% of its calls with a
    missing allele) and a copy of it with every fourth sample unphased in both modes, and
    the default index beside the sites-only `hg38_mega` in both modes (2,254,806 and 666 row
    blocks of `hg38_mega` list no carrier and are checked as rows, per sample 615,803 lines
    of the alternative alignments at one (AT)n repeat of chr22; completeness counts the
    127,735 indel records only `hg38_mega` holds and the 32,178 whose FILTER the search
    skips; before the sites-only density guard: with it, beside the rebuilt mega, 85,953 and 689
    row blocks, 11,414 lines at that repeat), each read as a run of 2.10.0 from its records, as is
    the README per-sample search with this release's code on the indexes of CRISPRitz 2.9.1 (format
    1, the last record of a split site, a store of every FILTER), which passes too (4
    `limit-last-alt-wins` lines). That search takes 6.5 min there. On the indexes this release
    built it took 97 min on 8 threads without the haplotype pre-check and the post-analysis in
    pieces, 76 min of it the SNP post-analysis, in the windows every allele coded makes dense
    (7,493 on chr22, 7,255 hyperdense; measured during development, on windows of 25/27), and it
    takes about 10 min with them (591 to 614 s on windows of 30/30, 8 threads, beside other runs
    on one node; METHODS.md §5). The SNP+indel oracle with the second
    deletions of its sites O and Q, the insertion of Y1 and an MNV marked `LowQual`
    passes in both modes, and fails where the run read a store of every FILTER (14 and 6
    gating findings); the same world searched with `CRISPRME_INDEL_SNP=0` is refused. On the
    documented chr22
    self-test (`complete-test`, as CI runs it) every benchmark passes soundness and
    `cas9_sg1617` completeness: CI's step, replayed verbatim, passes (about 4 min). The
    SNP+indel oracle passes in both profiles and both modes. The released 2.8.1's README
    searches give exactly the 4 rows per mode whose first aligned base is one an insertion
    adds (12 row blocks) and nothing else, and completeness their 1,306 carrier targets per
    sample (population-level the one such row placed more than `--merge` bp past its
    cluster), as they did to an earlier version of the check, with which the rest of this item
    was measured (this release's indel fixes over the released 2.8.1 image, indexes of format
    1): `cas12a_hbg`
    completeness on the self-test, removing `cas9_sg1617`'s 5 indel rows caught at each of
    their 5 clusters, CI's step failing on 2.8.1's self-test, the README guide and
    ACTGAAATCTGTAAGCAGGC without bulges passing. Corrupting 8 rows of the README per-sample
    run per class — the start moved by one, a REF base, the bulge count, a carrier added, a
    carrier dropped, the strand flipped, a target base — is caught on all 8, in the
    integrated table and in the alternative alignments. On 2.8.0, 10,093 row blocks per
    sample (4,661 targets that are not the reference with their named variants, the row at
    chr22:22322768 among them, 4,292 REF texts, 1,071 PAMs) and 1,931 population-level, and
    1,425 missing carrier targets. Genome-wide, soundness of the 2.8.1 README per-sample,
    population-level and TRAC runs reports that inside-insertion class only (1,111, 682 and
    1,332 row blocks, 70 to 100 s each with `--jobs 24`); completeness of the README
    per-sample run reports it again (63,651 carrier targets at 348 records, and 4 whose
    target at the anchor lost its highest-CFD block to such a row) and nothing else that
    gates, in about an hour on 40 processes (a background job, not the release gate). The
    SNP-row report finds nothing the documented rules do not explain on this release's
    per-sample runs but beside `hg38_mega` (below); on 2.8.1's per-sample run it reports 30 row
    blocks that list carriers whose slot of the SNP holds an indel that changes the target,
    which this release drops.
  - **Found with it**: three CRISPRme defects, each fixed in this release. On the SNP+indel
    oracle, the merge listed the unphased S19 on two alternative alignments weaker than its
    strongest: it keyed an indel row by Cluster Position, variant list and aligned target,
    not the aligned spacer, so the row of the alignment on which S19 was resolved with C
    (its SNP's base in a DNA bulge) was merged into an alignment whose column there faces
    the guide's A, which S19 carries (the merge keys an indel or MNV row by its aligned
    spacer too, below); a synthetic world of partly phased carriers searched through the
    real CLI (a deletion phased, the SNP it needs unphased) failed on the earlier merge key
    and passes on this release's, and `test/indel_snp_oracle/known_check_indel_rows.tsv`
    lists nothing. A search whose targets reach 27 nt (SaCas9: a 21-nt guide and a 6-nt PAM)
    lost, on an INDELS index of format 1 (CRISPRitz 2.9.1), those that start at a fake-indel
    window's first base (of 25/27; on chr22 of HGDP + 1000 Genomes, `CACTTTGGGAGGCCGAGGCGG` with
    `NNGRRT`, 2 mismatches, per sample: 2,103 carrier targets at 6 records, 2,088 of them
    the insertion chr22:17325232 A>AT's, the same on two fresh searches; an SpCas9 target,
    24 nt at most in these searches, never starts there holding its record): an index of
    format 2 holds them, and the same search of indexes CRISPRitz 2.10.0 built reports them
    all (its row at chr22:17325206 (+) lists the insertion's 2,088 carriers). CRISPRme's
    phased indel store kept every indel of a VCF whatever its FILTER, so on a VCF with
    records outside `PASS` and `.` a carrier was taken off an indel row's target, and off a
    SNP row, for an indel no fake-indel window of the search holds (the oracle with its
    sites O, Q and Y1 marked `LowQual`; Fixed, below). Not fixed, reported: `CFD_score` is,
    as documented, the higher of the REF and ALT scores, while the merge sorts on the ALT's
    (on an indel row the REF text is the reference read from its start, not a target: its
    score is the one printed on 99, 41 and 60 indel row blocks of the 2.8.1 genome-wide
    README per-sample, population-level and TRAC runs); the `hg38_mega` index 2.8.1 published
    reads its VCF otherwise than CRISPRitz's enricher does in its SNP rows (its rebuild of
    2.10.0 reads what the enricher reads: Changed, the mega's registry): they name SNVs whose
    FILTER is not `PASS` (chr22:11574550 C>G, `LOW_VQSLOD`; its registry holds all 78,116
    such SNVs of chr22) and an earlier record at 58 split sites of chr22 against the last at
    131 (57 of them a `PASS` record before a later `PASS` one, as chr22:11337076 G>C before
    G>T), so its SNVs outside `PASS` are rows CRISPRme may write or not, while its indel
    rows follow the enricher (the last record at 279 split sites, and at chr22:25093750 the
    `PASS` C>G before the `LOW_VQSLOD` C>T), as does its indel log (exactly its 222,283
    `PASS` indels of chr22); the variant genome CRISPRitz 2.10.0 builds from that VCF holds
    none of those SNVs, but its registry lists every ALT of a position and a sites-only
    dataset's SNP row substitutes each, so the fresh per-sample search beside it names one
    of the 74,025 SNVs of chr22 outside `PASS` that no passing record of either VCF holds in
    1 integrated row and 3,434 alternative alignments (chr22:12810728 (−),
    chr22_12810729_T_C, `ExcHet`, beside the `PASS` T>A the genome codes), the
    population-level one in none; and beside `hg38_mega` the merge, whose key for a SNP row
    is its Cluster Position and variant list, keeps `hg38_mega`'s worst-case alignment of a
    site under the HGDP + 1000 Genomes carriers of the same variants: 144 SNP row blocks of
    the per-sample run (65 lines of the alternative alignments, at 51 sites of chr22; 60 at
    23 sites on the indexes of CRISPRitz 2.9.1) list carriers for a target that holds more
    variant bases than the SNP they carry (chr22:11333697 (−), chr22_11333716_T_G: HG00271,
    HG00318, HG00369, HG00379, HG00864, NA06991, NA06993, NA18547), where the HGDP + 1000
    Genomes run alone lists them on an alignment that holds it (report-only).
  - Wired in: `PostProcess/test_check_indel_rows.py` (268 unit and mutation tests: a right
    row raises nothing gating, each corruption of it is caught, each documented limit and
    overlapping slot comes out under its own class, the checker's coverage gaps under
    theirs; the refusals; each release's reading of the data, told from a run's records; a
    split-form dictionary read and a raw one refused (`SplitFormDictionary`); the same
    verdict under every hash seed; and the checker holds no CRISPRme code) runs in
    `unit-tests.yml`, and `test_ci_workflows.py` pins the CI step;
    `validate-benchmarks.yml` runs the checker on the chr22 self-test output after
    `validate-test` (soundness of the six benchmarks, completeness of `cas9_sg1617` on
    chr22, about 4 min; a gating finding fails the step once every benchmark is checked, so
    the uploaded findings hold them all); `test/indel_snp_oracle/run_oracle.sh` runs it
    beside `oracle.py check`, both profiles, both modes, soundness and completeness, and
    fails on any gating finding; `docs/RELEASE_CHECKLIST.md` step 4c makes a real chr22
    HGDP + 1000 Genomes run (both modes, soundness and completeness) and genome-wide
    soundness of the README guide and TRAC a release gate. `test/benchmark/README.md` says
    what `validate-test` covers and what it does not, and METHODS section 8 states the
    method.
- **The mega index is rebuilt for 2.10.0 from the same merged VCFs, every part of it reading the
  records CRISPRitz's enricher reads: `seq_script/merge_panels/mega_rebuild.sh`.** The shipped
  `hg38_mega` index was built by CRISPRitz 2.9.1 (index format 1; the last PASS record of a split
  site coded alone; no `Q`), its registry and indel frequencies from every record of the VCF
  whatever its FILTER (the merge carried HGDP-2019's `LOW_VQSLOD` and `ExcHet` onto 2,442,989 SNVs
  and 1,885,916 indels genome-wide, which the enricher skips), and its VCF had no `INFO/AF`, so no
  indel row showed a frequency. The recipe: the build input keeps the `PASS`/`.` records, sets
  `INFO/AF` to `AF_max`, SNVs and indels alike (the as-run merge declares `AF_max` and wrote it on
  none of chrY's 177,968 PASS records, which get the largest of their sources' frequencies, as
  `AF_max` and `AF`; every other chromosome has it on all), and keeps one record of each REF>ALT at
  a position, the more frequent (its `INFO/AF`; on a tie, the earlier)
  (`PostProcess/prepare_mega_build_vcf.py`): the enricher merges two SNP records of one allele in
  its dictionaries but gives each indel record a fake-indel window and a log row of its own, while
  the stores hold an allele once, and the as-run merge wrote 8 indels on two lines each genome-wide,
  long deletions with one `AF_max` on both (chr1 1, chr4 1, chr7 1, chr10 3, chr13 1, chr21 1; no
  SNV; none on chr22 or chr14), so with both records the checks of chr21 fail; one
  `build-index-only` without `--samplesID` of its copy with the presence genotype `MEGA`, now
  carrying every ALT of a line (`PostProcess/synth_sites_gt.py`; `0/1` carried the first alone),
  builds the enriched genome, the SNP index, the fake-indel genome and its INDELS index (format 2)
  and the indel log; `MEGA` is taken out of the log and the per-sample dictionaries removed; the
  registry and the indel frequencies are built from the build input as the enricher reads it
  (Changed, below); `samplesIDs/hg38_mega.samplesID.txt`, which a search names, lists the five
  sources as pseudo-samples, as the shipped install does (a search of the install failed without
  it); and `PostProcess/verify_mega_chrom.py`, rewritten, reads the source VCF on its own and checks
  the registry (exactly the SNP alleles, each source's AF within 0.5/AN, the GLOBAL group exactly
  `AF_max` as a count over the summed nominal AN of the sources that carry the allele, where 2.8.1's
  allowed 1e-3, as wide as the frequency bound it feeds), the indel frequencies and the indel log
  (exactly the indel-path alleles, one log row each, no sample, `AF` = `AF_max`), the enriched
  genome (exactly the registry's alleles coded, no other base changed) and the build input (one
  record of each REF>ALT). On chr22 and chr14 (NRG, 2 DNA and 2 RNA bulges, as published; chr14
  measured during development, on fake-indel windows of 25/27, chr22 also with the release's engine)
  every check passes: chr22 982,192 of 1,101,148 records pass FILTER, 759,909 SNP alleles at 742,436
  coded positions, 222,283 indel-path alleles; chr14 1,882,699 of 2,001,087, 1,460,360 SNP alleles
  at 1,435,025 positions, 422,339 indel-path alleles; and the SNP and INDELS indexes and the indel
  log are byte for byte those of a two-build recipe validated before it (a sites-only SNP build
  beside `mega_build_indels.sh`'s); with one record of each REF>ALT they are unchanged there. On
  chr21 every check passes too (956,135 of 1,046,879 records, 1 of them a second record of one
  deletion, left out; 725,939 SNP and 230,195 indel-path alleles, the indel log a row each), where
  with both records its log held that deletion twice. The rebuild for this release ran it
  genome-wide, and its checks passed on all 24 chromosomes (`docs/INDEX_PROVENANCE.md`, 2.10.0,
  Gate A). The rebuild moves some sites: with every allele coded, the chain of rows within
  `--merge` bases runs further, so a site the shipped mega reports as a single-variant (or
  reference) row can lie inside a neighbouring site whose row is a combination (five guides, 4
  mismatches and 1 + 1 bulges, population-level, read by the merge's clusters, measured during
  development on fake-indel windows of 25/27: 7 single-variant sites on chr22 and 14 on chr14, up to
  CFD 0.193 at chr14:104,215,539 (+) of VEGFA site 3, and 3 and 2 reference sites, CFD up to 0.013),
  and where the frequency bound (below) ranks that combination after the others, the site it holds
  leaves the main tables with it (3 and 8 single-variant sites, CFD up to 0.017, and 2 and 1
  reference sites, CFD 0.001 or less; METHODS section 5). METHODS section 2,
  `docs/PRECOMPUTED_INDEXES.md` (mega), `seq_script/merge_panels/README.md`. The recipe builds the
  dataset whole, its VCFs, registry and indel frequencies too, in a working directory that holds
  none of it, and refuses one that holds the dataset's VCFs or a part it builds (its kit, indel
  logs, registry, indel frequencies, dictionaries or indexes) before it makes anything there. To put
  a kit it built in a data folder, run it in a new working directory and move its parts in place of
  the dataset's (`docs/TROUBLESHOOTING.md` §12 has the commands). Covered by
  `PostProcess/test_mega_rebuild.py` (the recipe end to end on the stub engine, the samplesID file
  it writes or keeps, and its checks failing on a registry that reads every record; a working
  directory that holds a part of the dataset refused with nothing made there, and the flow of §12
  run end to end), `test_prepare_mega_build_vcf.py` and `test_synth_sites_gt.py`.
- **The sites-only density guard: of a sites-only dataset, the candidates in windows of 2^20
  sequences or more are withheld from the SNP and the indel post-analysis, and listed.** A
  sites-only dataset (the mega) has no genotypes to tell which combinations of a window's alleles
  anyone carries, and with every allele coded its windows in the immunoglobulin loci and some tandem
  repeats spell 2^40 sequences and more: they match nearly any guide, as combinations of ten to
  seventeen variants nobody is known to carry (the three CFD-1.0 rows of the rebuilt mega's chr22
  lie in the (TA)n repeat at chr22:24,238,761-774), and cost most of a mega search's time.
  `PostProcess/sites_only_guard.py`, run by `post_analisi_snp.sh` and `post_analisi_indel.sh` on
  each chromosome's variant candidates before the analysis reads them, withholds a sites-only
  dataset's candidate whose window (the letters of its aligned target) spells 2^bits sequences or
  more (`window_density.guard_withholds`; 20 bits, `complete-search --sites-only-density-guard N`,
  `--no-sites-only-density-guard` off; the run's `.Params.txt` records it), writes the regions to
  `<out>_<chrom>.{snp,indel}.sites_only_density_guard.bed`, which the report merges into
  `sites_only_density_guard.bed` and counts in its inputs card, and says per chromosome what it
  withheld (the run's `log_verbose.txt`). The windows go to the dense-region list too, in the
  post-analysis's columns with `greedy` `withheld`
  (`<out>_<chrom>.{snp,indel}.sites_only_density_guard.high_variant_density_regions.bed`; the SNP
  side one line a window, as the post-analysis lists a dense window, and its four-allele positions
  in `...four_allele_positions.bed`; the indel side one line a region, `greedy` `withheld-region`),
  which `resultIntegrator.py` reads and the report bundles: a row the guard keeps in such a window
  keeps its `High_variant_density_region` note, which says the guard withheld a sites-only dataset's
  alignments of the window, and a row no window covers is noted by an indel region over it, which
  comes after the windows. On the rebuilt mega's chr22 (five guides, 4 mismatches and 1 + 1 bulges,
  population-level), against the same search unguarded, 101 rows in a withheld window keep their
  window's note in the guard's wording, 34 that no window covers get an indel region's, and none
  loses its note. A genotyped dataset's rows, resolved per sample or checked by the carrier gate,
  which drops none, are not guarded, nor are the reference rows. Five guides, 4 mismatches and 1 + 1
  bulges, population-level (measured during development, on fake-indel windows of 25/27, the timings
  on a shared node): on chr22 it withholds 107,038 of the rebuilt mega's 280,112 SNP and 5,782,488
  of its 7,476,229 indel candidates, and the search takes 1.35 to 1.46 times as long as the same
  search of the shipped mega, in five measurements (41.9 against 30.6 min, side by side), where
  unguarded it took 4.4 to 4.9 times as long (136.5 min), and it writes 20,810 rows against the
  unguarded search's 20,940, 130 fewer; of the unguarded search's sites (the merge's clusters of the
  two searches' merge inputs), 232, each written as a combination of 4 to 17 variants (203 in IGL),
  are gone, 81 are written from another alignment (26 at the same start), 48 are split into 150 by
  the withheld alignments that chained them, and 20,579 as before (321 rows not written, 191 new,
  each a combination of three or more variants), every site it changes written unguarded as a
  combination of four or more variants, all 56 single-variant rows the rebuild adds kept; on chr14
  (IGH) 3,373,484 of 3,651,632 and 34,248,990 of 36,946,128, and 1.53 to 1.73 times as long (72.0
  against 45.9 min; unguarded, 12 to 16 h were projected). On the shipped mega's chr22 it writes
  20,093 rows against 20,099 unguarded; of the unguarded search's sites (the merge's clusters of the
  two searches' merge inputs), 7, each written as a combination of 11 to 16 variants in IGL or a
  (TA)n repeat, are gone, 1 is split in two (chr22:22,905,391 (−) of ACTGAAATCTGTAAGCAGGC a site of
  its own, the chr22:22,905,398 (−) site it was chained to written from another alignment), 2 more
  are written from another alignment at the same start, and 20,089 as before. METHODS section 5.
  Covered by `PostProcess/test_sites_only_guard.py` and `test_complete_search_flags.py` (a value of
  the flag that is no number of bits, or outside 1 to 64, and both flags together are refused before
  the output folder is made); the real-data indel check reads a run's guard from its BEDs and takes
  such a row for one CRISPRme does not write (`limit-density-guard`; `test_check_indel_rows.py`).
- **In a search of a sites-only dataset, the carrier gate ranks a combination below the frequency
  bound after the others: demoted and labelled, never dropped.** A C2 alignment
  -- two or more variants, one or more not in any phased panel the gate reads -- whose variants'
  frequencies fail the safeguards' bound (their product under 1e-06, or the rarest under 0.001; on
  `mega` a SNP's `AF_max` as its registry holds it -- a count over the summed nominal allele
  numbers of the sources that carry the allele, so for a rare allele of one small source up to
  about a tenth off the VCF's `AF_max` (on the rebuilt mega's chr22, 4,761 of the 4,762 bound
  verdicts are those the VCF's `AF_max` gives) -- and an indel's `AF_max` from its indel
  frequencies; a sites-only dataset's frequencies are read first, so that beside a genotyped
  dataset a SNP both list takes the mega's, whose rows the bound demotes) is state `below the
  frequency bound`, counted in the sidecar
  (`C2_below_bound`), labelled `... (below the 1e-06 / 0.001 bound, ranked after the others)`,
  and ranked after every other row in the views ranked by the score of that alignment, in the
  table of the C1 rows after the top-1000, out of the validation panel's thresholds and the risk
  card; the integrated results are unchanged. Without the genotype oracle the gate runs on a
  sites-only dataset all the same (status `bound`): every alignment of two or more
  variants is C2 (`not checked against phased haplotypes (no panel)`), checked against the bound
  alone; in a per-sample search beside a genotyped dataset it reads the rows that name no carrier,
  the sites-only dataset's, against the genotyped dataset's store. In a search of genotyped
  datasets alone the bound stays information. On the rebuilt mega's chr22 (five guides, 4
  mismatches and 1 + 1 bulges, population-level, status `bound`), 2,157 of the 4,762 C2 rows are
  below the bound, and the 100 rows that lead the five guides' CFD rankings (20 each) held 61
  combinations below it, and hold none once they are ranked after the others: 25 combinations
  within it, 22 single-variant and 53 reference rows, where there were 6, 5 and 28 (the shipped
  mega: 1,571 of 4,065 C2 rows below the bound, 40 of its top 100); on its chr14 (IGH) 3,235 of
  6,330 C2 rows, and 70 of the top 100 before, none after. METHODS section 5. Covered by
  `PostProcess/test_haplotype_prioritizer.py`.

- **A per-sample search skips the raw targets no sample's genotypes can produce (the exact haplotype
  pre-check).** On the indexes CRISPRitz 2.10.0 builds, which code every allele, the immunoglobulin
  loci hold nearly all of a variant search's raw targets (chr22, the README guide, NRG, 4
  mismatches + 1 DNA + 1 RNA bulge: 766,427 SNP raw targets, 98.6% of them in IGL), and almost none
  is a sequence anybody carries. Before a raw target is expanded into the haplotypes its carriers
  have, it is now tested against the samples' genotypes: every row the per-sample post-analysis
  writes puts, at each variant column, the reference base or an ALT one of its carriers carries
  there, so a raw target gives a row only if one sample, free to take at each column the reference
  base or any ALT it carries there (its union, with no phase), reaches the mismatch budget and the
  PAM; one no sample reaches is skipped, and its reference row is still written. The test is per
  column (a mismatch an ALT fixes, a PAM base an ALT admits) over samples held as bits of integers,
  so it costs a few integer operations a column. It is a bound, never a guess: it never skips a
  target a row comes from (its unit test compares it with every choice of alleles of every sample:
  3,000 random windows, both strands, bulged or not, and 1,500 with a 5′ PAM), and on chr22 the
  README, NRR, TRAC and VEGFA site 3 searches, and the IGL, IGH and IGK loci alone, give the same
  files with it on and off (44 data files each, byte for byte). It runs per sample on the
  observed-haplotype path and the dictionary path within `CRISPRME_IUPAC_CAP`, never on a
  registry-only dataset (sites-only, or downloaded without its genotypes). The real script's tests,
  each against the same run with the pre-check off, skip and keep raw targets with no bulge, an RNA
  bulge or a DNA bulge, on both paths, as one process and in pieces, read a minus-strand target at
  its forward positions, and leave a registry-only dataset's rows alone. On chr22 it skips 755,137
  of the README guide's 764,435 raw targets with a variant letter (98.8%).
  `complete-search --no-haplotype-precheck` (or `CRISPRME_HAPLOTYPE_PRECHECK` set to 0, false, no or
  off, in any case, as `CRISPRME_POSTPROC_PIECES` below) turns it off; the run says per chromosome
  how many it skipped, or that it is off (stdout, `log_verbose.txt`). See [`METHODS.md`
  §5](METHODS.md#search-speed-on-indexes-that-code-every-allele-the-haplotype-pre-check-the-k-skip-and-the-post-analysis-in-pieces).
- **The indel post-analysis tests an overlaid target's carriers first.** An overlaid target of
  the fake-indel genome gives the rows its indel's carriers have, each holding at a code column
  the reference base or a base the carrier carries there. A second indel that breaks a slot
  takes that slot's carrier away or, unphased, makes the carrier PUTATIVE, which can add a row
  none of its slots holds, but one still made of the carrier's own alleles: a target no carrier,
  free to take any of those at each column, can have within the budget and the PAM gives no
  row, and is now skipped before the second indels of the phased indel store are read for it
  (the window breakers). The indel post-analysis is the same in both analysis modes, and so is
  this check: on chr22 it tells 2,904,141 of the README guide's 2,904,487 overlaid targets (all
  but 346), per sample and population-level. Its unit test compares it with every choice of
  every carrier, DNA bulges at code columns among them, and the real script gives the same
  files with it on and off, on targets that include one at exactly the mismatch budget and one
  whose code column no genotype covers. The switch above turns it off too, and the indel
  post-analysis then says so in `log_verbose.txt` ("indel-snp: carriers-first pre-check off").
- **The K-skip: a population-level search with `--max-degeneracy K` skips, before expanding
  them, the raw targets every row of which would rest on more than K ambiguous columns.** Every
  row the cap lets through rests on at most K, and every row within the budget and the PAM rests
  on at least the mismatches it must fix plus the PAM columns whose reference base the PAM does
  not admit: a raw target needing more than K gives none under the cap, and only its reference
  row is written. It writes what the cap alone writes (its unit test compares the bound with
  every choice; on chr22 the README guide's population-level search with K = 4 skips 753,990 of
  its 764,435 raw targets with a variant letter and took 8 to 10 min on 16 threads, 16 to 18
  min with the K-skip off, with the same files, measured during development on fake-indel
  windows of 25/27; on windows of 30/30, 8 threads beside other runs on one node, 555 s against
  1,358 s), and the switch above turns it off too (the log then says the K-skip is off).
  `--max-degeneracy` stays off by default.
- **The post-analysis runs each chromosome in pieces over the search's threads.** Up to now the
  SNP and the indel post-analysis ran one process a chromosome, so the IGL locus of chr22 ran on
  one core. Each chromosome's clustered raw targets are now cut into up to `--thread` ranges of
  lines (at least 16,000 a range for SNPs, 50,000 for indels; `CRISPRME_POSTPROC_PIECE_LINES`),
  the ranges of every chromosome run on one pool of `--thread` workers (bounded by memory as
  before), and a merge (`PostProcess/merge_pieces.py`) joins their files. Each piece starts up
  as one process does over the whole chromosome and analyses its own lines, so it writes the
  rows one process writes for them; the companions keep the first row of each identity, as one
  process does. A CRISPR-Bulge score's last digit depends on which rows share a batch of the
  scorer (80 of 890,496 population-level chr22 rows differed when scored in other batches), so
  the pieces leave their rows unscored and the merge scores them in exactly the batches one
  process forms: the files are byte for byte those of one process (chr22 README per sample and
  population-level against the same searches as one process a chromosome, every data file).
  `CRISPRME_POSTPROC_PIECES=0` (or false, no or off, in any case) runs one process a
  chromosome. The SNP pieces read the chromosome's dictionary keys from a copy written once a
  chromosome: JSON, which loads as data whoever wrote it (it sits in the run's output folder,
  which its group can write under a umask of 002, and loading a pickle runs what it names),
  made 0600 in a pieces' folder made 0700 (modes that keep others from reading or writing it,
  not from putting a folder of their own in the place of the pieces' one where they can write
  the output folder). The indel pieces read the windows of the indel log their lines need, and
  the carriers of every line of the records those windows are of: a record on two VCF lines (an
  MNV, or an indel read without its phased store) lists the carriers of both, whichever window
  a piece holds (a piece reading the carriers of its own windows alone would drop the other
  line's: `test_indel_overlaid_rows`), and a piece keeps none of the carriers of the records it
  holds no window of (on chr22 of HGDP + 1000 Genomes the log's carriers are 340 MB of text, and
  a piece holds 88 to 101 MB once it has started, at 8 pieces: `test_postproc_pieces`). The
  analysis' arguments reach the pieces through a file of a folder the pool makes in `$TMPDIR`
  (`tempfile.mkdtemp`), never under a name another user of a shared `/tmp` could make first.
  `log_verbose.txt` keeps one piece's output and what the others add, but their own run times,
  the notes one process ends a chromosome with (the pre-check's count, the dense windows), which
  the merge writes from the pieces' counts, and the chromosome's run time ("Post-analysis SNP of
  chr22: done in 101.2 s (16 pieces)"). On chr22 of HGDP + 1000 Genomes, the README guide's
  per-sample search took 98 min with neither the pieces nor the haplotype pre-check and 9.1 min
  with both, on 16 threads (measured during development, on fake-indel windows of 25/27); on
  windows of 30/30 it takes 614 s with both on 8 threads, beside other runs on one node, and 975
  s as one process a chromosome (METHODS.md §5).
- **A search warns above 1 DNA + 1 RNA bulge on a variant index that codes every allele.** On
  such an index (format 2, CRISPRitz 2.10.0; or none installed yet where the installed
  CRISPRitz builds one) the variant search of the dense loci explodes above the default budget,
  a cost no step after the search removes: on IGL alone (chr22, HGDP + 1000 Genomes, the README
  guide, NRG; the variant search alone, 16 threads; measured during development, the indel
  search on fake-indel windows of 25/27) the SNP search writes
  755,963 SNP raw targets at 4 + 1 + 1, 5,097,095 at 4 + 2 + 1 and 33,657,519 at 4 + 2 + 2
  (27.9 GB of memory) at the default cap of 6, where the indel search writes 204,453,499 (157
  GB); IGH needed 225 GB at 4 + 2 + 1; with the cap at the budget's sum, 7,885,211 at 4 + 2 + 1
  (a cap of 7) and 93,753,487 at 4 + 2 + 2 (8; 75 GB), which the warning quotes too, with the
  cap of each count. A `--max-total-edits` of 3 or less keeps a wider budget near the
  default's cost (6 + 2 + 2 wrote 618,209 SNP raw targets there at a cap of 3, 4.5 million at 4,
  14.7 million at 5), so the warning counts the most edits an alignment can have (the smaller
  of the cap and mm + bDNA + bRNA) and is given only above 3: `complete-test`'s 6 + 2 + 2
  benchmarks at a cap of 3 get none, those at 5 one. `complete-search` prints it on stdout and
  keeps it in the run's `.Params.txt` (`Bulge_budget_note`, in the report's bundle); the search
  script prints it in `log_verbose.txt` before the variant search, a web search's too, which
  runs that script alone (`index_fit.py wide-budget`); the web's help and guide say what 2
  bulges of a type cost there. The dense regions a search meets are listed in
  `<out>.high_variant_density_regions.bed` (Changed). A haplotype scan of those regions, which
  searches the samples' own haplotypes there in place of the IUPAC search, is planned for
  CRISPRme 2.10.1, with no index rebuild (its engine hooks are in CRISPRitz 2.10.0); it is to
  make such searches exact and tractable per sample (a population-level search reads no
  haplotype, and keeps the IUPAC search there).

### Changed
- **The published indexes are built again for 2.10.0, and checked before the publish** (METHODS §11;
  `docs/INDEX_PROVENANCE.md`, 2.10.0, records each archive). The index set's 26 archives — 16
  indexes, the 7 companions of the variant panels and the 3 enriched-genome kits — were built on
  2026-11-14 and 2026-11-15, on two nodes (ml008: the reference indexes, HPRC and the mega; ml007:
  HGDP + 1000 Genomes), every row exit 0, from one image: CRISPRme `db50986`, and CRISPRitz 2.10.0
  (`4ded5e6`) compiled, in the environment of an unpublished release candidate of 2.8.1, the image
  route, since the release image is built from tags the build precedes (sha256 `e95dd278…`; its
  base, binaries and tools are recorded). Their inputs, each checked against a list of checksums
  before the build: hg38's 455 FASTAs; HGDP + 1000 Genomes' re-phased BCFs and 2.8.1's normalised
  VCFs of them, sha256 equal to HF's; HPRC Release 2's Minigraph-Cactus graph v2.1 (below), split
  per chromosome; the mega's merged VCFs of five sources, sha256 equal to HF's; gnomAD's metadata
  and 1000 Genomes 2021's samplesID, which name the samples' populations. The reference indexes were
  built on 16 threads, HGDP + 1000 Genomes on 64, HPRC on 32, the mega on 16, as each recipe sets it
  (a `.bin` file's bytes depend on the threads, its targets do not). What they hold:
  - the reference indexes and HGDP + 1000 Genomes' all 455 contigs of hg38 (the Cas12a TTTN
    indexes 454: `chrUn_KI270539v1`, 993 bp, holds no TTTN site), HPRC's and the mega's chr1-22, X
    and Y, as 2.8.1's indexes of each panel;
  - HGDP + 1000 Genomes 127,666,429 SNP alleles (2,486,165 more than 2.8.1's build, which coded
    the last record of a split site alone) and 17,192,381 indels, 4,091 phased samples; HPRC
    36,719,470 and 12,361,907, 232 phased samples; the mega 48,731,015 and 13,853,753 indel-path
    alleles, sites-only;
  - 388.76 GB for the 23 index and companion archives, as `publish-index` packs them (measured
    before the publish), and 3.44 GB for the kits; a panel's first index, with the panel's
    Dictionaries bundle and genotype store, which a download of it fetches, is 50.13 GB for HGDP +
    1000 Genomes, 32.55 GB for HPRC and 26.06 GB for the mega (its bundle alone), the PAM's
    reference index aside.

  Each gate ran on the indexes as built. **Gate A** (integrity: `crispritz.py index-info` on every
  index and sub-index, the rebuild's `postcheck`, each panel's counts recounted from its VCFs, the
  kits' SHA-256 and member lists, nothing changed after its row) passed on both nodes. **Gate B**,
  the real-data checker on the searches B1-B14 genome-wide, found 790 gating findings on its first
  run, none from the indexes; each was fixed in the search or the checker or documented as a limit
  the checker classes as non-gating (under Fixed and the known limits below), and the 88 checks run
  again on the final code have none. **G5**: each index pruned to a narrower PAM gives the
  dedicated index's rows, byte for byte (`ACTGAAATCTGTAAGCAGGC` per sample, 4 + 1 + 1, genome-wide:
  NRG 183,207 rows, NRR 387,782, NGG 85,347). **The timing gate**: 11 of 13 pairs within twice
  2.8.1's time (the Speed summary above; the population-level search of HGDP + 1000 Genomes with NRG
  at 2.20 times, a known limit). **The docs' figures** were measured on these indexes: the install
  (from the Hub on 2026-11-18, a 71.46 GB download, 153.39 GB installed, a peak of 159.25 GB while
  it unpacks; reference-only 21.33 GB and 44.14 GB, a peak of 64.30 GB), memory and time at 4, 8,
  16 and 32 threads (README §0), the general index's cost. The archives were published on
  2026-11-18: the SHA-256 of each index and companion archive, and its size as the Hub holds it,
  are filled in from the Hub in `docs/INDEX_PROVENANCE.md` (`docs/RELEASE_CHECKLIST.md`, E, step
  5).
- **The default search budget, 1 DNA + 1 RNA bulge, is every search's.** complete-search (given
  neither `--bDNA` nor `--bRNA`, up to the bulges an index it
  can use or build holds) and the web form (its simple mode, and its Advanced panel's defaults,
  which offer up to 2 of each) took it already; `assembly-search`, given neither, took **no**
  bulges, and its web tab the form's 1 + 1: it now takes 1 DNA + 1 RNA bulge, searching each
  haplotype on an index of its own, and says so (`--bDNA 0 --bRNA 0` for none; given one of
  them, the other is 0, as complete-search's). The help of complete-search, assembly-search and
  build-index-only says the default (build-index-only's 0 + 0 builds an index of N = 1, which
  the default search cannot use: it needs N = 2, and the web's ceiling N = 3, as the published
  indexes are), METHODS §5 states it, the web user guide no longer tells a user to raise the
  Max edits slider for a deeper search (with the Advanced panel at its defaults, 4 + 1 + 1, the
  slider caps a total of 6), and the search examples of `docs/PRECOMPUTED_INDEXES.md` take it
  (they gave 2 + 2, which the default `--max-total-edits` of 6 prunes). Covered by
  `test_assembly_haplotype_genomes` (assembly-search given no bulges passes `--bDNA 1 --bRNA 1`
  to each haplotype's search, and the refusal that names it says so; both fail on the code
  before it).
- **CRISPRme and CRISPRitz share their major.minor version; this release is 2.10.0, after 2.8.1.**
  CRISPRme X.Y.z requires CRISPRitz X.Y.* (2.10.z, then 2.11, ...), patch numbers are
  independent, and a breaking change in either package -- an index format, the enricher's output
  -- bumps the minor of both, so the versions that go together can be told at a glance
  (`docs/RELEASING.md`, Version policy). CRISPRme skips 2.9.x to meet CRISPRitz 2.10.0; up to
  2.8.1 the two numbered apart (CRISPRme 2.8.1 runs on CRISPRitz 2.9.1).
- **The image and `install_from_source.sh` build CRISPRitz 2.10.0, and the Bioconda recipe pins
  `crispritz >=2.10.0,<2.11`.** CRISPRitz 2.10.0 writes index format 2, codes every allele of a
  split multi-allelic site (the four-allele symbol Q where they cover A, C, G and T) and reads
  every record's `AF` (its CHANGELOG). The pin is the Dockerfile's `ARG crispritz_ref`, which
  `install_from_source.sh`'s `CRISPRITZ_REF` default equals; the recipe's bound, the next minor,
  keeps out a CRISPRitz that may change the index format or the enricher again (the version
  policy above; 2.8.1's release docs asked for `>=2.9.1,<2.9.2`). When CRISPRitz gets a patch,
  the image and the source install pin the exact CRISPRitz a release was tested with, and the
  recipe's lower bound moves up only to a patch that fixes something CRISPRme depends on, so it
  can be below the image's (`docs/RELEASING.md`, the release checklist and the release skill
  say so). The other way round, the crispritz 2.10.0 recipe carries
  `run_constrained: crisprme >=2.10.0`, so that conda puts CRISPRitz 2.10.0 beside no earlier
  CRISPRme, none of which reads index format 2: CRISPRme 2.7.9, 2.8.0 and the first Bioconda
  build of 2.8.1 ask for `crispritz >=2.9.0` with no upper bound, and 2.8.1's build 1 for
  `crispritz >=2.9.1,<2.10`. The image fetches the tag or the commit
  `crispritz_ref` names (`git fetch` of the ref, where `git clone --branch` took a tag or a branch
  alone), so a pull request's CI can build, before CRISPRitz's tag exists, the CRISPRitz commit a
  release is tested with: until CRISPRitz's tag `v2.10.0`, `docker-multiarch.yml`'s and
  `web-e2e.yml`'s image builds passed `crispritz_ref=` CRISPRitz feat/2.10.0 commit 4ded5e6, which
  reads a VCF's REF and ALT in upper case, below (the branch's later commits change none of its
  engine: its docs, and one CI job's runner), each line under a comment `(remove at release)`,
  which the release checklist removes once the tag is pushed.
- **CRISPRitz 2.10.0 reads a VCF's REF and every ALT in upper case, as VCF 4.x does, and so do
  CRISPRme's readers of the VCF itself** (its `docs/MULTIALLELIC_ENRICHMENT.md` §2.1, §2.9 and §6.7;
  an ALT holding `<`, a symbolic allele, as written). Its enricher read them as written up to 2.9.1:
  an SNV whose ALT is written in lower case was not coded, though its dictionary listed the
  carriers, so their targets through it were never searched (in a synthetic world of such an SNV,
  two carriers' perfect target was never reported), `C>G` and `c>g` at one position were two
  alleles, and the indel log and the fake-indel windows kept the VCF's case. Now such an SNV is
  coded and searched as any other, two records of one REF>ALT in two cases are one allele (one
  dictionary entry with the carriers of both), and the dictionary, the indel log and the fake-indel
  windows name every record in upper case. CRISPRme's readers of the VCF read it so too:
  - the mega recipe (`mega_rebuild.sh`): its registry (`build_mega_registry.py`) holds a SNP ALT
    written in lower case as its upper case, which the genome codes (it held no such ALT), and
    merges `C>G` with `c>g`; its build input (`prepare_mega_build_vcf.py`) keeps one record of a
    REF>ALT written in two cases, where it kept both (the enricher would write two log rows of
    one allele); its checks (`verify_mega_chrom.py`) read the source VCF in upper case, as the
    log names every record, and find a REF>ALT on two records of the build input in two cases.
    The mega's merged VCFs hold 13 deletions written in mixed case, on chr3, chr4, chr5, chr10,
    chr12, chr18 and chr21: with CRISPRitz 2.10.0 the recipe failed its checks on each of those
    seven chromosomes ("indel log alleles ...: N more, N missing"), and passes;
  - the real-data checker (`scripts/check_indel_rows.py`) checks an SNV whose ALT is written in
    lower case on an index of CRISPRitz 2.10.0 (format 2), which it refused on every release,
    and still refuses a run whose VCF holds one near what it checks on a genome that does not
    code it (an index of format 1, a run of an earlier CRISPRme, or one whose enriched genome,
    where its working directory holds it, does not code it: an engine before this rule) or
    whose run does not tell;
  - the input validator's full scan (`validate_inputs.py`) keys every REF>ALT in upper case in
    its survey of repeated REF>ALTs, which keyed an SNV's ALT as written, and no longer warns
    that an SNV ALT written in lower case is not coded.
  CRISPRme's readers of the engine's dictionary and stores are unchanged: a dictionary of
  CRISPRitz 2.10.0 holds no lower-case allele, and on an index of an earlier CRISPRitz they read
  a lower-case ALT, which its genome does not hold, as no allele (`site_alleles.read_records`,
  `indel_snp_cis.parse_dict_value`, the Tier-0 and Tier-1 compiles). The published panels hold
  no SNV written in lower case (HGDP + 1000 Genomes 6 deletions, on chr1, chr2, chr10, chr17 and
  chr21; the mega 13; HPRC, normalised as CRISPRme builds it, 108,178 records, all indels, in
  v2.0 of its graph, 2.8.1's input, and 37,546, all indels, in v2.1, 2.10.0's): on
  them only the indel log's rows and the fake-indel genome's bases of those records change, to
  upper case, and every index, dictionary and store is the same (measured in CRISPRitz's
  MULTIALLELIC §2.9). Covered by `PostProcess/test_build_mega_registry.py`,
  `test_build_mega_indel_af.py`, `test_prepare_mega_build_vcf.py`, `test_mega_rebuild.py`,
  `test_check_indel_rows.py` and `test_validate_inputs.py` (each fails on the code before it).
- **The fake-indel window is 30 reference bases on either side of an indel (CRISPRitz 2.10.0; 25
  before and 27 after up to 2.9.1), and every reader takes each window's width from its own indel
  log row.** A target of L bases (guide and PAM) with b DNA bulges holds an indel's change on its
  window only where L + b <= LEFT + 2 and L + b <= RIGHT + 1 (LEFT + 1 at an MNV or complex record):
  31 on 2.10.0's windows, every published index's motif at up to 2 DNA bulges (LEFT = RIGHT = Lmax -
  1 + bmax, Lmax = 29: a 21-nt guide and an 8-nt PAM, the longest the general K=8 index serves;
  bmax = 2, the web's most DNA bulges), 27 (26 at an MNV) on 2.9.1's, which a 27-nt site (SaCas9's
  21-nt guide, Cas12a at 23 nt) with a DNA bulge, and a 28-nt one (CEP290's 22-nt SaCas9 guide) at
  every budget, exceeded whatever the index (METHODS §4). `overlay_indel_snps.LEFT_FLANK = 25` was
  the one place CRISPRme held the width. Read against a window of 30, it mapped the window's bases
  from its 26th through the ALT's last to the wrong reference position, or to none where they have
  one; the bases before and after them mapped right, and rows kept their places (the post-analysis
  places a row by `POS - 1 - start`). So the overlay left the five flank bases before the REF
  without their SNP codes, or gave them a neighbour's (all five went uncoded only for an ALT of five
  or more bases), and gave the ALT's last five bases (all of a shorter ALT) codes, where none
  belongs, but for two cases that read right by chance: at an MNV, whose REF and ALT have one
  length, the flank bases past the ALT's length kept their own codes (three of the five at a 2-base
  MNV), and an ALT longer than five bases kept its bases before its last five uncoded. And an
  SNP+indel row next to the indel named a wrong SNP allele or carrier, or was lost (on the test
  windows of 30/30, which hold indels only, 9 of 40 rows lost, 2 with other carriers, and 7 wrong
  rows written). The constant is gone: `indel_window` takes a window's left flank from its log row,
  `POS - 1 - start` (the start its `CHR` field records), which `map_fake_offset_to_real`,
  `overlay_sub_fasta`, `count_coded`, `parse_log_indels` and `indel_snp_cis.build_offset_to_real`
  (now given the indel's POS) take, so an index of either release, published or reused, reads right.
  Each INDELS sub-index records the windows it was built from (`.index_meta.json`'s `indel_window`;
  25/27 is inferred for an index of format 1, which only CRISPRitz 2.9.1 and earlier build). A
  search refuses a sub-index beside an indel log of other windows (an index kept beside an
  enrichment made again: the log would place every row of it wrong), and so does `build-index-only`
  of one in place, which also warns of any other INDELS index of the dataset so mismatched and of an
  enrichment in place whose windows the installed CRISPRitz does not write (`crispritz.py`'s
  `INDEL_LEFT`/`INDEL_RIGHT`), saying how to enrich the dataset again: an enrichment of 25/27 is one
  of CRISPRitz 2.9.1 or earlier, which differs from one of 2.10.0 in its SNPs too (2.9.1 enriched
  only the last ALT of a site written on several records: 1,711,938 SNPs on chr22 of HGDP + 1000
  Genomes against 1,757,775), so the advice removes all that came from it, each path absolute and
  quoted: its enriched and fake-indel genomes, its dictionaries and indel logs, its dict-less tiers
  and every index of the dataset in the working directory's library
  (`indel_window.enrichment_stores`; its phased indel genotype store and a sites-only registry come
  from its VCFs alone, and stay: one whose manifest says so by its `data_type` or, as every
  published mega's, which has none, by its aggregation of INFO AF fields,
  `indel_window.registry_data_type`). A dataset whose finished enrichment is not in place is not
  enriched anew beside the stores an earlier enrichment of other windows left (its tiers or an index
  of it, which its indel logs, an INDELS index of it, or a variant index of it in index format 1
  tell; with all of those removed, nothing tells them): `build-index-only` refuses before it builds
  anything, and so does a search that would enrich the dataset itself (the search script runs
  `indel_window.py reenrichment`), each naming what to remove; beside the stores of an enrichment of
  the installed CRISPRitz's windows, the same enrichment of the same VCFs, a dataset is enriched
  anew as before. A sites-only dataset (its VCFs name no sample, else its registry says so:
  `indel_window.sites_only`), as the mega, is not enriched anew beside the windows its logs or
  INDELS indexes record, whatever their width: CRISPRitz writes a window for an indel where a sample
  carries it, so an enrichment of its VCFs holds none, and its windows come from an enriched-genome
  kit whose indels a synthetic sample carries (`seq_script/merge_panels/mega_rebuild.sh`, the mega's
  recipe of 2.10.0, builds the whole kit so; up to 2.8.1 `mega_build_indels.sh` built its fake-indel
  half); enriched anew, as CRISPRme 2.8.1 did silently, it lost every indel off-target. Every
  message on it points to that kit, its archive and kit of CRISPRme 2.10.0, or that recipe, not to
  `build-index-only`, and names no registry of it among what came from the kit (a sites-only
  registry comes from the VCFs, and stays). The recipe builds the dataset whole, its VCFs, registry
  and indel frequencies too, so the messages name it run in a new working directory, its parts then
  moved in place of the dataset's, each path named (`docs/TROUBLESHOOTING.md` §12 has the commands).
  Every message, the search's and the indel search's notes of windows too short among them, names
  the removal of the kit in place by absolute path, and a note names the dataset's indexes by a
  `find` of each name pattern (`<PAM>_<N>_<genome>+<dataset>` and its `_INDELS`, in the working
  directory's library and in the `--index-path` one: `find <library> -mindepth 1 -maxdepth 1 -name
  '*_[0-9]_<genome>+<dataset>' -not -name '.*' -exec rm -rf -- {} +`; the pattern takes an N of up
  to 9, an index of up to 8 bulges of each type, which every build of the web and the README is),
  which also takes those its search builds from the old kit after the note is printed, and does the
  same pasted into bash or into zsh (Fixed). An INDELS index of another enrichment than the
  dataset's indel logs is named for its rebuild with the variant index of its name, which a build
  makes with it from one enrichment and which holds no window to tell its own, by the search's
  refusal, by `build-index-only`'s warning and by the download's. §12's commands run in bash
  whatever shell they are pasted into (`bash -euo pipefail -s "$DATA" "$NEW" "$SRC" "$REPO"
  <<'EOF'`), stop at the first command that fails, take the recipe's PAM file from the repository (a
  data folder that CRISPRme 2.8.1 set up has none), and remove nothing from the data folder until
  the recipe has built the whole dataset, passed its checks and left every part they move in
  (`test_mega_rebuild` runs them from the state a search's note leaves, and with the recipe failing
  in three ways, the data folder then unchanged). On chr22, with the published registry and its
  kit's log of 25/27 or 30/30 and no kit, `build-index-only` refuses the mega in 1 s, nothing built,
  no registry named; with the 25/27 kit in place it builds and warns with that advice, whose removal
  leaves the registry, the indel frequencies and the VCFs, and the flow it gives rebuilds the kit
  and searches it. Nor is an index built from an enrichment in place whose fake-indel genome holds
  other windows than the dataset's indel logs record (`indel_window.fake_window_disagreement`: each
  window where its log row's `FAKEPOS` places it, an `N` after it, its left flank the row's
  `refseq`), as where a download installs an index's logs, dictionaries and tiers beside an
  enrichment made by another CRISPRitz: such a build would record the logs' windows on each INDELS
  sub-index, and every search would read it with them, every indel row misplaced. `build-index-only`
  refuses that enrichment before it builds anything, a search before it builds an index from it and
  before it puts the SNP codes on its fake-indel genome, the overlay itself refuses such a genome
  (`overlay_indel_snps.NotItsLog`), `pool_index_indels` a chromosome so cut, and `download --what
  index` warns of it. On an enrichment of CRISPRitz 2.9.1 of chr22 of HGDP + 1000 Genomes beside
  logs of 30/30, its INDELS index removed, the README guide's search refuses in 89 s, the genome
  unchanged, and `build-index-only` in 1 s, nothing built; with its own logs the search builds that
  index from it (25/27 recorded) and gives the tables of the same search before this change. On
  every row of the chr22 enrichments of the gate configurations (HGDP + 1000 Genomes at 30/30 and at
  25/27, CRISPRitz 2.9.1's own, HPRC, its unphased copy, the mega, the self-test's) genome and logs
  agree, and a 25/27 genome read with 30/30 logs, or the other way round, disagrees at its first
  window. `complete-search` warns on its console and in its parameters (`Indel_window_note`), and
  the indel search in its `log_verbose.txt` (the only place a web search says it), when the search's
  targets with its DNA bulges need more bases than a dataset's windows hold. `download --what index`
  says when an archive's windows are not the installed CRISPRitz's (2.8.1's 25/27) and names any
  other INDELS index of the dataset its logs no longer match, any other variant index of it in index
  format 1 beside the logs of an archive of 30/30 (an earlier CRISPRitz's, from an enrichment of its
  own, whose alleles a search would read with the archive's carriers), and an enrichment of it in
  place that the archive's logs do not describe; `publish-index` records the windows in the
  archive's manifest. The input validator's warning of an indel near a chromosome's start takes the
  installed CRISPRitz's window (a POS below 31, was 26) and says that the enricher skips it (it said
  Python wraps the slice, which 2.9.1 fixed). The real-data check reads the windows from the run's
  own indel log (else its INDELS index's record), and refuses a run of 2.10.0 that says neither
  where its VCF has indel records, saying why (no indel log of the dataset in the run's working
  directory, a log with no row, or one whose rows hold two widths); a chromosome whose VCF holds no
  indel record reads `fake-indel windows none: no indel record`, which gate 4c accepts (it failed a
  genome-wide check of a panel with a chromosome free of indels). Measured on chr22 of HGDP + 1000
  Genomes (4,091 samples), each dataset enriched anew and every index built by `build-index-only`,
  against the same searches on windows of 25/27 (this release's code before the change, its
  CRISPRitz writing 2.9.1's windows): the README guide (NRG per sample and population-level, NRR),
  the TRAC guide, the three repeat-rich guides population-level, HPRC chr22 and its unphased copy in
  both modes, the default index beside `hg38_mega` population-level, SaCas9's 21-nt
  `CACTTTGGGAGGCCGAGGCGG` at 2 mismatches, CEP290's two 22-nt `NNGRRN` guides (4 mismatches, without
  bulges and with 1 + 1) and HBB's 23-nt Cas12a guide give the same rows, line for line; per sample
  the three guides and the index beside `hg38_mega` give the same integrated rows, and the same
  alternative alignments but for their CRISPR-Bulge columns (8 of 93,753 and 5,303 of 762,645 lines:
  the same score printed in another format, a difference in its sixth digit, which the model's
  float32 scoring takes from the batch it scores a target in, or the CRISPR-Bulge block naming
  another of a site's near-tied alignments). SaCas9's 21-nt guide at 4 + 1 + 1, 3 + 2 + 0 and 2 +
  1 + 1, its 22-nt and 23-nt forms (`G`/`AG` before it) at 2 mismatches with up to 2 DNA bulges, and
  a 23-nt Cas12a guide of the same Alu (`TTTG` `GGAGGCCGAGGCGGGCGGATCAC`, 2 + 2 + 0) report the
  targets that 25/27 held in no index, the carriers the check counted under `limit-window-reach`
  there (from 3 records and 2,098 carrier listings to 66 and 10,924 a search; METHODS §8): each on a
  row of its own or among the alternative alignments of a site it joins, whose rows then count it in
  `Other_motifs` (at two sites a recovered alignment heads the row, the one it replaced listed among
  the alternative alignments; at one it replaces the worse alignment 25/27 held of the same target;
  at one it takes the block of fewest mismatches and bulges, which places a bulge at the other of
  two equal bases in three alternative alignments). Nothing else changed. Every run passes the check
  (0 gating) with no `limit-window-reach` line, and the general K=8 index (`--prune-pam`) gives the
  dedicated `NNGRRT` index's rows for the 21-nt guide at 2 + 1 + 1 byte for byte, on either width.
  At the window's design point, a 29-base site (the same guide with CjCas9's 8-nt `NNNNRYAC`) at 2
  mismatches and 2 DNA bulges, the general index gives a dedicated `NNNNRYAC` index's rows byte for
  byte, and both pass the check with no `limit-window-reach` line, where on 25/27 the search says
  its targets exceed the windows and the check counts 6 records (22 carrier listings) past them. The
  23-nt SaCas9 guide at 3 DNA bulges (32 bases, past what 30/30 holds) says so on its console, in
  `Indel_window_note` and in its log, and the check counts its targets past the window under
  `limit-window-reach` (10 records, 1,910 carrier listings). On an enrichment of 25/27,
  `complete-search` says so on the same three channels. On an enrichment of CRISPRitz 2.9.1 of chr22
  of HGDP + 1000 Genomes (format-1 NRG indexes, 25/27), `build-index-only`'s advice, its rm run from
  another directory, gives a fresh 2.10.0 build's dataset file for file (genomes, dictionaries,
  indel logs, tiers, phased indel store and indexes, their records included; 2.8.1's reference index
  stays, which is no dataset's), and the README guide's per-sample search on it that build's tables
  byte for byte, passing the check (41 findings, 0 gating; without the IntOGen driver annotation
  that 2.8.1 install holds and the fresh build's folder does not, with which the IntOGen column
  differs, on 50 integrated rows and 145 lines of the alternative alignments, and nothing else);
  with the enriched genome alone removed, `build-index-only` refuses the dataset and changes
  nothing, and with the variant index removed too, that search refuses it before it enriches it. The
  fake-indel genome is 14% larger (15.6 MB against 13.7 MB on chr22), an INDELS index 21% to 22%,
  and CRISPRitz's search of it about 30% slower (one thread on chr22: 33 s against 25 for the README
  guide, 114 against 89 for the three repeat-rich guides), for targets in a flank, which the
  post-analysis drops: the README guide's whole per-sample search took 96 min against 95, both
  without the haplotype pre-check and the post-analysis in pieces (METHODS §4).
- **The two known limits of CRISPRitz `add-variants` that 2.8.1 stated are given as those of an
  index CRISPRitz 2.9.1 or earlier built, every one published until the rebuild for this
  release.** At a split multi-allelic site only the last record's ALT is searched, and a record
  whose `INFO` has `AF` at another place than the VCF's first record has none. METHODS (sections
  2, 3 and 8), the README, `docs/INDEX_PROVENANCE.md`, `docs/INPUT_FORMATS.md`,
  `docs/PRECOMPUTED_INDEXES.md`, `docs/DESIGN_mega_index.md` and the panel recipes of
  `seq_script/merge_panels/` gave them as this release's limits, most of them as to be fixed in
  the next release, and the input validator's warning of a VCF whose records hold `AF` at
  different places in `INFO` said that CRISPRitz reads it at the first record's place, where a
  later record gets a blank `AF`. Each now says that CRISPRitz 2.10.0 codes every ALT of such a
  site and finds each record's `AF` by its key, so that an index it builds, as every one rebuilt
  for this release, has neither limit. Covered by `PostProcess/test_site_alleles.py`,
  `PostProcess/test_generate_report.py` and `PostProcess/test_validate_inputs.py`.
- **The check that an index is whole follows the index format it was built in.**
  `build-index-only` and the search check an index before they take it: each `.bin` whole, and no
  contig that holds a site without its trees. That check read every `.bin` of format 2 as "not a
  tree (numLeaves=-28747197)", never ran its full-part test on one, and judged every contig by
  format 1's rule, under which a contig whose only sites lie at its ends holds none: on an index of
  format 2 a lost `.bin` of such a contig passed for a contig with no site. It now reads format
  2's header (as searchTST checks it), targets and end magic, and applies the rule of the format
  each index was built in, read from its own `.bin` files, not from the installed CRISPRitz,
  which need not be the one that built it. An index with no `.bin` -- the sub-index of a chromosome
  whose indels hold no site -- is judged by the format it records (`.index_meta.json`), else by its
  sibling sub-indexes', else by format 2's rule (which errs only by asking for a rebuild). A folder
  whose `.bin` files are of both formats, which no build writes, is refused as put together from
  two builds. Checked against the real engine (`test/index_format2/check_real_engine.py`): with
  a development build of CRISPRitz's format 2 without Q, 224 of 224 checks over 60 random contigs,
  7 PAMs (NGG, NRG, NNGRRT, the 5′ TTTV, PAM-less K = 3, 4 and 8) and budgets 0 to 3, every count
  of a contig's sites equal to the targets the engine wrote and all 45,304 cuts of its files told;
  with a development build of CRISPRitz 2.10.0, on contigs holding Q among their bases, 252 of
  252 (those 224 and, for each index, a file of it damaged in nine ways, each read as
  `crispritz.py index-info` reads it) and all 255,442 cuts told; with 2.9.1, 196 of 196.
- **A search takes an index the installed CRISPRitz reads ahead of one it would stop on.** Of a
  library holding an index of format 2 and one of format 1 that serve a search, the scan took the
  format-2 one when its budget was the smaller, and then stopped on it under CRISPRitz 2.9.1
  (CRISPRme 2.8.1); it took the format-1 one before 2.8.1, misreading the other. The
  search script's scan and complete-search's now rank an index the installed CRISPRitz reads
  first, and take the other only where none serves.
- **A search of an index of format 1 by CRISPRitz 2.10.0 says what it lacks, and how those sites are
  searched.** In the search's `log_verbose.txt` (the search script's stdout: not on the console of
  `complete-search`), once for each index it takes (a variant search with bulges takes three: the
  reference, variant and INDELS indexes): `NOTE: <index> is in index format 1 (built by CRISPRitz
  2.9.1 or earlier): it lacks the sites whose guide lies within a few bases of a contig end or an N
  run, which an index built by CRISPRitz 2.10.0 or later holds (METHODS section 9).` It goes on `To
  search them, move <path> out of the way and build it again with crisprme.py build-index-only
  (which keeps an index it finds in place)` only where the install builds the index again from what
  it holds, and a search takes the one built again: a reference index from the genome folder, and a
  variant or INDELS index from the dataset's enriched genome or fake-indel genome in place (`, from
  Genomes/<ref>+<vcf>.`) with its VCFs, which `build-index-only` takes too, in the working
  directory's `genome_library`. Of a variant or INDELS index the install cannot build again it says
  what building it again takes that the install does not hold -- the dataset's VCFs; its enriched
  genome, without which the whole dataset is enriched again from the VCFs first; or its fake-indel
  genome -- and that `Where <vcf> is published, its archives rebuilt in index format 2 hold them`.
  An install of downloaded indexes (`download --what index`, the README's Quickstart) holds neither
  VCFs nor an enriched genome: the note had its variant and INDELS indexes moved out of the way too,
  and `build-index-only` then stopped on the dataset (`Error: VCF folder 'hg38_HGDP1kGP' ... not
  found under .../VCFs/`, exit 1). With a development build of CRISPRitz 2.10.0, genome-wide on a
  mirror of such an install of 2.8.1's `NRG_3_hg38+hg38_HGDP1kGP` (one guide, NRG, 4 mismatches + 1
  DNA + 1 RNA bulge, per-sample), the search's notes are those three: the reference index's says to
  move it and build it again, and those of the variant and INDELS indexes that `building it again
  with crisprme.py build-index-only takes the dataset's VCFs (VCFs/hg38_HGDP1kGP), which this
  install does not hold`, as `build-index-only` of the dataset says (exit 1, `Error: VCF folder
  'hg38_HGDP1kGP' from .../list_vcf.txt not found under .../VCFs/`). On hg38 chr22 (the guides and
  samples above), the install CRISPRme 2.8.1 built with CRISPRitz 2.9.1, laid out as a download (no
  VCFs, no enriched genome, no per-sample dictionaries), gives the 10,927 rows of the install as
  built (above), byte for byte, and the three notes; `build-index-only` of the dataset stops as its
  notes say (exit 1, every `.bin` unchanged); with the reference index moved out of the way as its
  note says, `build-index-only` builds it in format 2, and the per-sample search gives the 10,928
  rows of format 2 above, byte for byte (the row more, the perfect match at chr22:11,118,987, is a
  reference site), with the other two notes, and the reference search the 9,211, with none. The same
  install as built (its VCFs and enriched genomes in place): the notes of its variant and INDELS
  indexes say to build them again from `Genomes/hg38+hg38_hgdp300` and
  `Genomes/hg38+hg38_hgdp300_INDELS`; `build-index-only` alone keeps the three indexes, every `.bin`
  unchanged; with each moved out of the way as its note says, it builds all three in format 2, and
  the per-sample and reference searches give the same 10,928 and 9,211 rows, with no note. With its
  VCFs and no enriched genome, those two notes say that building them again takes the enriched
  genome, or else the VCFs, from which the whole dataset is enriched again first. Each of these
  searches ends with exit 0 and nothing on stderr. A search takes an index of an `--index-path`
  library other than the working directory's `genome_library` before one built again there -- its
  reference index from that library alone, and its INDELS index from beside its variant index -- and
  of one there the note said the same: built again as it said, the index was not searched, and the
  next search stopped (`ERROR: no matching reference index under --index-path`; `ERROR: INDELS index
  ... is not beside its variant index in ... (--index-path), and a search builds no index there`).
  Of such an index it now goes on `A search builds no index in the --index-path library: to search
  them, replace <path> with one built again by crisprme.py build-index-only (which builds into the
  genome_library folder of its --path, and keeps an index it finds there in place)` (with `from
  Genomes/<ref>+<vcf>` after `build-index-only` for a variant or INDELS index), and `, or run this
  search without --index-path` (under `--prune-pam` too, which no longer needs `--index-path`: an
  entry below) where the search then builds every index it needs: a reference search, or a variant
  one with the dataset's VCFs, enriched genome and fake-indel genome in place; without them it finds
  no variant index, and stops (`Error: no variant index here serves this search ...`). With a
  development build of CRISPRitz 2.10.0, of indexes CRISPRitz 2.9.1 built, in a library outside the
  working directory: a reference search (NGG, 2 mismatches + 1 DNA + 1 RNA bulge; two contigs, each
  with a perfect match from an `N` run's edge) with `--index-path` gives the 2 rows of format 1 and
  that note; with the index moved out of the way and built again in the working directory, as the
  note said, it stops (exit 1); with that one put in its place, it gives 4 rows and no note, as does
  the search without `--index-path`, which builds the index itself, and the search of a library
  named `genome_library` in another folder, the index built there with `build-index-only --path`. A
  per-sample search of the dataset of `check_boundary_rows.py`, its three indexes in such a library
  and its VCFs, enriched genome and fake-indel genome in the working directory, gives the 7 rows of
  format 1 and the three notes; with the INDELS index moved out of the way and built again in the
  working directory, it stops (exit 1); with each replaced as they say, and without `--index-path`,
  it gives the 13 rows of the same search on indexes built in format 2, byte for byte, and no note.
  With the working directory laid out as a download (the dictionaries, no VCFs and no enriched
  genome), the reference index's note offers no search without `--index-path`, which stops (exit 1,
  `Error: no variant index here serves this search`), and the notes of the variant and INDELS
  indexes are those above; with the reference index replaced as its note says, those two remain.
  Under `--prune-pam` (a development build of CRISPRitz 2.10.0; a 3 kb genome holding one site of
  the README's guide, its `NGG_2` index built by CRISPRitz 2.9.1 in such a library; NGG, 2
  mismatches + 1 DNA + 1 RNA bulge), the note ends as it does without it, where it said `, or run
  this search without --index-path and --prune-pam (which needs it)`, and the search it names,
  without `--index-path` and with `--prune-pam`, builds the index in format 2 and gives the same
  row, with no note. Each of these searches that does not stop ends with exit 0 and nothing on
  stderr. `test_index_format2` does the same through `build-index-only` and the search script on
  stub engines. The note `--prune-pam` gives of a flank wider than its PAM, and the warning of a
  flank built before CRISPRitz kept an `N` in it, are given of an index of format 1 only.
- **The `--prune-pam` note of a flank wider than its PAM says that a PAM is reported on the wrong
  strand only under CRISPRitz 2.9.1.** Of an all-N index of format 1 whose flank of *K* nt is
  wider than the PAM's *L*, the note, on stdout and in the run's `.Params.txt` (`Prune_pam_note`),
  said that a − strand PAM exactly *K − L* nt from a contig's start `is reported on the + strand
  at another position`. CRISPRitz 2.9.1's search does so: that PAM's window starts at the contig's
  first base, which it reads as a window of the + strand. 2.10.0's reads it as the − strand window
  it is, in an index of either format, as it reads that of a − strand PAM at a contig's first
  base, so under 2.10.0 the note said it of a site the search reports right. It now says it only
  under a CRISPRitz that reads index format 1 alone (2.9.1), and the PAMs such a flank does not
  index under either. With a development build of CRISPRitz 2.10.0, of an 8-nt-flank index that
  CRISPRitz 2.9.1 built (`build-index-only` with a 28-nt all-`N` PAM file: index format 1) of a
  contig holding an NGG site on the − strand whose PAM starts 5 nt from its start and one on the +
  strand within it, a `--prune-pam` NGG search gives both on their own strands and at their own
  positions, the two rows a dedicated NGG index gives under either engine, and the note without
  that clause; with 2.9.1 it gives the − strand site at 2 on the + strand (the dedicated index: at
  5 on the − strand), and the note with it. An 8-nt-flank index that 2.10.0 built (format 2) gives
  the same two rows and no note. Each of these builds and searches ends with exit 0 and nothing on
  stderr. METHODS §9, `docs/PRECOMPUTED_INDEXES.md`, `docs/DYNAMIC_PAM_INDEX_COMPAT.md` and the
  general-index card in `docs/hf/` say that this misread is 2.9.1's, and `complete-search --help`
  gives the limits of a wider flank as those of index format 1.
- **The side of an index of format 2 is the one its header records.** The search script,
  complete-search, complete-test, the coverage check, `build-index-only` and the web read it there
  before `.pam_build`, which an index built by `crispritz.py` itself, or downloaded, may lack.
  `build-index-only` read `.pam_build` alone: over a 5′ PAM-less index of format 2 that had none,
  it took the shipped 3′ `PAMs/20bp-NNN-NO-PAM.txt`, said the index was already present and
  recorded that file on it, whose 3′ geometry the web then read, and a 3′ search refused the index
  as a 5′ build "(as its .pam_build records)", which recorded 3′; and it refused a 3′ index of
  flank 4 that had none, given a 3′ PAM file of that flank, as "a PAM-less index that records no
  side of the guide". It now records a PAM file on such an index only when it is of the side the
  header records: given one of the other side, it builds that file's index beside it, under the
  name that says its side (the names of this release, under Changed), saying the header records
  the other side, and it refuses one of its PAM alone, which says no guide length and so takes the
  index's own name; the web takes the index's geometry from its header, the PAM name of
  `.pam_build` only where that record's geometry is the header's, and offers the index to a
  search of that side alone; and a search that refuses an index for its side says which of the
  two it read. With a development build of CRISPRitz 2.10.0 and this release's code, on a
  genome of three contigs: of a 5′ PAM-less index that `crispritz.py index-genome`
  built (`NNN_2_bx`), the web reads `(None, 23, -3)` and offers it to a 5′ search, not a 3′ one;
  `build-index-only` with the shipped 3′ PAM file says `NNN_2_bx is an index for a PAM on the 5'
  side of the guide (as the header of its .bin files records): it is left as it is, and this index
  is built beside it, as 20-NNN_2_bx.`, records nothing on `NNN_2_bx` and the 3′ file on
  `20-NNN_2_bx` (exit 0, nothing on stderr), and a 3′ search takes `20-NNN_2_bx`; with a 5′ PAM
  file, `build-index-only` keeps `NNN_2_bx` and records that file, the web reads its name and the
  5′ geometry, and a 5′ search takes `NNN_2_bx`, each with exit 0 and nothing on stderr. Of a 3′
  index of flank 4, `build-index-only` with a 3′ PAM file of that flank keeps it (exit 0) and
  records that file.
- **The second-indel check of an indel row reads no base beyond its chromosome.** The haplotype
  window `_breaking_slots` writes around an indel target ran past the chromosome's ends by up to
  the target's length and the indels' (the positions it read from the dictionary were clamped at
  the start only); a target of an index of format 2 may end on a chromosome's last base or start
  on its first. The window now stops at both ends. No row changes: a comparison with a base
  beyond the chromosome failed already. Every other window CRISPRme reads around a row is the
  row's own bases (the scores take the aligned pair alone; the variant lookups read the row's
  span, guarded where the reference comes back short), and an indel row lies wholly in its own
  fake-indel window, the windows being joined by one `N` (checked through the real CLI above).
- **METHODS §9, `docs/PRECOMPUTED_INDEXES.md`, `docs/DYNAMIC_PAM_INDEX_COMPAT.md` and the README**
  say which limits at contig ends and `N` runs are format 1's, and which were CRISPRitz 2.9.1's
  alone: a − strand PAM at a contig's first base reported on the + strand, which 2.10.0 reports on
  its own strand from an index of either format, and a + strand PAM on a contig's last bases found
  by no search, which 2.10.0 finds without bulges and from an index of format 2, but not from one
  of format 1 (`docs/PRECOMPUTED_INDEXES.md` said both of any search). They say what format 2
  holds, and that the equivalences of a PAM-less index with `--prune-pam` and of budgets hold
  between indexes built for the same guide length (an index built for 20-nt guides holds sites at
  contig ends and `N` runs that one built for 21-nt guides does not).

- **Two VCF records of one REF>ALT at a position are one allele: their carriers are merged, a
  haplotype slot carrying the ALT if either record puts it there, with the rsID and AF of the more
  frequent record.** CRISPRitz 2.10.0 merges them in the dictionary, slot by slot
  where a sample's two calls are phased alike, and otherwise keeping the call with more copies of
  the ALT (the earlier on a tie) as it is; CRISPRme's dictionary readers (the Tier-0 and Tier-1
  compiles, the dictionary path of the SNP post-analysis, the indel path) merge two entries of one
  ALT, or a sample listed twice in one entry, that reach them from another enrichment, slot by slot
  where the calls are phased alike, and otherwise keeping the call with more copies of the ALT
  (the earlier on a tie) as it is, as the enricher does (`site_alleles.merge_gt`: CRISPRitz's
  `_gt_union`'s output on 20 pairs of calls, in its test). They read an SNV's REF in upper case,
  as VCF 4.x does, and its ALT as the dictionary writes it (the indel path's reader of a classic
  install's dictionary read the ALT in upper case: see Fixed). A dictionary of CRISPRitz 2.10.0,
  which reads REF and ALT in upper case, lists C>G and c>g as one entry (the entry on lower case,
  above); one of CRISPRitz 2.9.1 coded C>G and c>G alike but listed them as two entries of G
  (its dictionary compared an SNV's REF and ALT as written), which the readers take for one
  allele (`site_alleles.read_records`): such a pair, which stopped the Tier-1 compile (`duplicate
  (pos, alt) record (1004, 'G')` in a synthetic world), now builds, the rows those of the same
  calls written on one line, and a classic install, which read the pair as two alleles of G (an
  alternative alignment listed the second line's carrier alone, under `chr21_1004_c_G`, and
  missed the first's), lists both lines' carriers, with the ID and AF of the more frequent line,
  as for two lines written alike. An indel written on two VCF lines
  is one allele too, in one case or in two: the readers
  of the phased indel genotype store (the indel path's, the SNP rows' and the carrier gate's) read
  its REF and ALT in upper case and merge its two lines by the same rule, and so does the indel
  path where it reads the indel log's carriers (an MNV, or an install without the store: see
  Fixed). Up to
  2.8.1 two entries of one ALT stopped the Tier-1 compile of the whole chromosome (`duplicate
  (pos, alt) record`), and up to CRISPRitz 2.9.1 the later record's
  entry replaced the earlier's. A sample that the merge leaves with two ALTs of the position on
  one slot is resolved without phase (see Fixed). Covered by `PostProcess/test_site_alleles.py`,
  `test_indel_genotypes.py`, `test_snp_row_indel_carriers.py` and `test_haplotype_prioritizer.py`.
- **The input validator says what CRISPRme does with a VCF line that lists several ALTs, and with
  positions that hold several records, and looks for such lines on every run.** It warned only at 10
  ALTs or more, in the opt-in `--full_input_validate`, of an allele-index substring match the
  enricher stopped making in CRISPRitz 2.8.4 (CRISPRitz #44); it now warns on any line of two or
  more ALTs, in the full scan and in the first 1,000 records of each VCF on every run. A position's
  split records (`bcftools norm -m -any`, one ALT each, the published panels' form) no longer warn
  as dropped duplicates; two records of one REF>ALT warn that their carriers are merged; a line of
  several ALTs warns that each of them is given the line's first ID, and that split, each ALT's
  record holds the whole ID column, which a SNP's rows give whole and an indel's by its first ID
  (see the known limit below); and the full scan counts the positions that hold two or more
  lines of several ALTs (one a base each, FILTER `PASS` or `.`), whose allele numbers the readers
  cannot tell apart on an index of an earlier CRISPRitz (CRISPRitz 2.10.0's split form ties
  them: the entry on lines of several ALTs under Fixed), naming up to five, as the bounded scan of
  every run now does among a VCF's first 1,000 records. The survey of records that repeat a
  REF>ALT reads an indel's or MNV's REF and ALT in upper case, as CRISPRme reads them (HPRC chr22:
  179 indels on two lines, of which 140 in two cases, which it compared as written and counted
  none of), and an SNV's REF and ALT in upper case too, as CRISPRitz 2.10.0 reads them (C>G beside
  c>g, which it counted none of either: see the entry on lower case under Changed).
  `gnomAD-converter --multiallelic` says, in its help, on stdout and in
  the README, what it writes: a position's SNP records joined into one line and its indel records
  into another (`bcftools norm -m+`), with the converter's genotypes, which are unphased (`1/2`),
  and how CRISPRme reads them. Covered by `PostProcess/test_validate_inputs.py`.
- **A known limit, stated with its scale: an indel row gives its record's first ID, and so does each
  ALT of a VCF line that lists several ALTs.** CRISPRitz `add-variants` (2.10.0, as 2.9.1) writes
  the first ID alone into the indel log for every indel record, whatever the number of its ALTs, and
  into the per-sample dictionary for each ALT of a line of several; no reader of either can recover
  the others. A SNP of a record of one ALT keeps the record's whole ID column, which CRISPRme gives
  as one item (`rs1;rs2`). So where the ID column lists one ID per ALT (`rs1;rs2`, as
  `bcftools norm -m+` and `gnomAD-converter --multiallelic` join them), the rows of the second and
  later ALTs give the first's (`rs1`) as their `Variant_rsID`, with the tiers, with the dictionary
  or both; and a record of a split VCF (`bcftools norm -m -any`, the published panels' form) keeps
  the line's whole ID column, which its SNP rows give whole and its indel rows by the first ID. The
  mega's VCF lists two IDs for 68,017 of the 222,283 PASS indel records of chr22
  (`22:22652455:TTATG:T;rs1372713682`, whose rows give `22:22652455:TTATG:T`), the HGDP + 1000
  Genomes panel's for 8 of its 240,557; the sites-only (mega) registry builder, which names the
  mega's SNPs, gives each ALT of a line its own ID where the ID column lists one per ALT. Lines of
  several ALTs come from a user's VCF, HF's raw HPRC `vcfwave` VCFs (33,993 on chr22, whose IDs are
  graph IDs, not rsIDs), the 2019 HGDP data `complete-test` uses, and
  `gnomAD-converter --multiallelic`. METHODS section 8 and the input validator's warning on such a
  line say so. Checked through the real CLI with CRISPRitz 2.10.0: a line `rsB1;rsB2` A>G,C gives
  the rows of C `rsB1`; and a synthetic set, in all four layouts (tiers, tiers and
  dictionary, dictionary, population-level), gives a record `rsI1;rsI2` AA>A of one ALT `rsI1` on
  its indel rows and a record `rsS1;rsS2` A>C `rsS1;rsS2` on its SNP rows.

- **The known limits of 2.10.0, stated with their scale where it was measured** (METHODS §10,
  "Known limits of 2.10.0").
  - **Two indels on one haplotype.** A fake-indel window holds one indel. A listed carrier whose own
    target holds a second indel that pushes a SNP the row names out of the target stays listed on
    that row, which names the SNP its own target does not hold. How often depends on the guide: on
    HGDP + 1000 Genomes the release gate's genome-wide checks (4 + 1 + 1) count 9,059 listings of
    this limit (the class `limit-two-indels`, each shape) at 435 sites by 3,583 samples for the
    three repeat-rich guides per sample, almost all VEGFA site 3's in GT repeats (one of its
    alternative alignments, chr2:2,873,200 (+), lists 2,972 carriers so; rebuilt from the VCF, 8,693
    of the 9,059, at 260 sites, are of that shape, 8, by 6 carriers at 8 sites, five of VEGFA site 3
    and one of EMX1, are of another, the carrier's own target, its bases the row's, starting one to
    three repeat units before the row's through one or two more indels in the repeat, 357
    hold the row's target with every variant it names, and in 1 a second deletion takes two bases
    out of the target: METHODS §10), and 128 at population level; for the README guide with NRR, 3
    per sample and 1 at population level, the same beside the mega; none for the gate's other
    searches (the README guide with NRG, TRAC, CEP290, SaCas9, Cas12a, the ACTGA guide); on HPRC, 1
    per sample. On 1000 Genomes chr22, a search of seven guides at 4 mismatches and 2 DNA and 2 RNA
    bulges, per sample, lists one (NA20515 on chr22:50,299,296 (+) of VEGFA site 1). The same limit
    leaves targets unreported: a target that a haplotype holds only through two indels or more is
    not generated, so no row lists that haplotype's carriers for it. The gate's chr22 checks count
    such targets, per sample, at 7 sites for the README guide with NRR (3,425 listings by 1,770
    samples, each at 5 or 6 edits and a CFD below 0.0004) and 3 with NRG, 343 for the three
    repeat-rich guides (VEGFA site 3's 305 reach a CFD of 0.35, and 3 edits), 5 on HPRC (205
    listings, each at 6 edits and a CFD of 0; 16 more sites there need an MNV: the next item), 9 for
    TRAC, 2 for the ACTGA guide and 9 for SaCas9's 21-nt guide at 2 mismatches and no bulge, two of
    them perfect matches (43 at 4 + 1 + 1); none for the CEP290 and Cas12a guides (METHODS §10 gives
    each search). No fix is planned yet: the haplotype scan planned for 2.10.1 writes the lines the
    search writes, one indel per window.
  - **An MNV beside an indel on one haplotype.** No store the search reads holds an MNV, so a
    carrier whose haplotype holding a row's indel also holds an MNV that changes the target is
    listed for the target that haplotype would hold without it. Of 2.10.0's panels only HPRC v2.1
    has MNVs (702,193 of its 49,547,631 records; 2.8.1's archives of HPRC v2.0 hold them too); its
    genome-wide search of the README guide at 4 + 1 + 1 lists carriers so 1,163 times at 94 sites
    per sample (232 samples) and 558 times at 73 sites at population level (229 samples), each row
    at a CFD of 0.085 or less (the strongest, chr5:177,802,035 (+) at 0.084, lists the 206 carriers
    of its deletion, 177,802,052 TTATTTAA>T, for a sequence no HPRC haplotype holds: each of the 317
    haplotypes with the deletion holds the MNV 177,802,060 AA>GG too), and its SNP rows 3,334 times
    at 219 sites (the check's SNP-row report). The real-data check counts them as
    `limit-indel-row-mnv` and `limit-snp-row-mnv` (the first gated as `variant-missing` until its
    genome-wide run on HPRC). It leaves targets unreported too: one that a haplotype holds only
    through an MNV and a second indel-path record (an indel, or another MNV) is not generated, as
    one held through two indels is not; the gate's chr22 check of that search counts 21 sites of
    targets held only through two or more indel-path records, and, rebuilt from the VCF, 16 such
    sites (18 listings by 8 samples; 7 of the sites through MNVs alone) need an MNV, each at a CFD
    of at most 0.0164. A fix needs the MNVs' phased genotypes in a store built with the panel's
    Dictionaries; 2.10.1 is to build it (HPRC's Dictionaries rebuilt, its index as it is), which
    takes such a carrier off a row of a sequence it does not have. A target held only through an MNV
    and a second indel-path record stays unreported.
  - **A SNP row's carrier whose indel reaches past the store the search read.** A per-sample search
    reads the phased indel store only within 500 bases of its SNP targets, so a carrier whose
    haplotype holds an indel in the target that adds or deletes more bases than that, less the
    target's length, cannot be read and is left off the SNP row, even where its bases are the row's,
    unless other SNP targets near it widened what was read (METHODS §4). The release gate's check
    finds one: NA19185, left off two SNP rows of HPRC's search of the README guide per sample,
    chrX:1,408,064 and 1,408,065 (+), through a deletion of 1,365 bases of whole repeat units (6
    report-only lines of the check's SNP-row report; none on the per-sample searches of HGDP + 1000
    Genomes). 2.10.1 is to read the store over the frame a haplotype's own indels need.
  - **A target wholly inside a tandem repeat.** The merge reads a row's place on the haplotype
    from its own bases, and in a microsatellite that holds a whole target the target's
    alignments can fit different places: the target can then be split over two rows, or written
    twice. A model of microsatellites around insertion anchors, at 1 DNA + 1 RNA bulge and
    `--merge` 3, split 134 targets and wrote 15 twice in 10,000 trials; no search of real data
    checked has such a target, and no row is lost or wrong. A fix is planned for 2.10.1.
  - **An unphased call of two ALTs.** An unphased carrier is listed for every non-empty subset of
    its variants in the target (METHODS §4). For a call of two ALTs at one position (`1/2`), whose
    two slots both hold an ALT there, that takes in a subset that needs the reference base at the
    position, which its genotype rules out: the carrier is listed, PUTATIVE, on that row too. The
    real-data check counts such listings as `limit-snp-row-unphased` (non-gating), a class that
    takes in other calls of unknown phase too. The panels of 2.10.0 hold no such call, measured on
    their VCFs (2.8.1's archives of HPRC v2.0 were not): HGDP + 1000 Genomes holds no unphased
    genotype, HPRC v2.1 holds them on chrY alone (28,876,207 genotypes of 127 samples, each with a
    missing allele, none ruling out the reference base at a position: METHODS §10), and the mega no
    genotype; so no index of 2.10.0 meets it, and a VCF of one's own can, where its size was not
    measured.
  - **An unphased carrier on a classic install.** On an index built without `--samplesID` (the
    classic dictionaries, no Tier-1 store), an unphased carrier in a VCF that is otherwise phased
    is listed only on the row of the union of its variants in the target, not on every subset as
    the Tier-1 path lists it: the dictionary path puts an unphased call on both slots, and the
    per-haplotype pruning keeps the largest combination. 2.8.1 does the same. An index built
    with `--samplesID`, as every published variant index of a genotyped panel is, lists every
    subset; the size on a classic install of one's own was not measured.
  - **What the real-data check does not check.** It does not read `Variant_info_spacer+PAM`, nor
    whether an alternative alignment is one the merge should have folded into a better one
    (Added: the unit tests and the SNP+indel oracle's planted sites check both). And it refuses
    (exit 2) a run whose VCF holds a split SNP site (two or more lines of an SNV ALT at one
    position) on a chromosome it checks, where nothing in the run tells whether its genome codes
    every allele (Added, the check's Releases): an index of format 1, as 2.8.1 published, tells
    it; one of 2.10.0 tells it where its `.bin` headers flag Q, as they do on a chromosome where
    its sites hold a position of four bases; else an enriched genome in the working directory
    tells it at a split site where an earlier line holds an ALT the last line does not (two
    lines of one SNV REF>ALT, case twins such as `C>g` beside `C>G` among them, never tell). An
    index download holds no enriched genome, so there only the variant index tells it.
  - **Searches above 1 DNA + 1 RNA bulge in dense regions** (the warning under Added). On an
    index that codes every allele, the IUPAC search of the immunoglobulin loci and some tandem
    repeats grows by orders of magnitude above the default budget, and can run for many hours
    or run out of memory. The haplotype scan planned for 2.10.1 is to make them tractable per
    sample.
  - **Population-level searches of a dense panel in its dense loci** (the timing gate). Coding
    every allele makes some loci dense, the immunoglobulin loci among them, and the
    population-level analysis reads no haplotype, so the haplotype pre-check (Added), which skips
    per sample the raw targets no sample carries, skips none of their windows: the release gate's
    genome-wide population-level search of the README guide with NRG on HGDP + 1000 Genomes took
    2.20 times 2.8.1's time (2 h 29 min against 1 h 8 min, 32 threads; 2.21 times the released
    2.8.1's run beside it), where the gate's per-sample searches of HGDP + 1000 Genomes took 0.95
    to 1.30 times, HPRC's searches 0.90 and 0.96 and the mega's 1.18 to 1.21. Its search phases
    took about 2.8.1's time; its SNP post-analysis of chr14 (IGH), chr2 (IGK), chr4 and chr22
    (IGL) took 2,474, 1,626, 853 and 765 s (2.8.1's per chromosome was not timed). 2.10.0 is
    released with it (decided on 2026-11-16); a faster population-level post-analysis of the
    dense loci is planned for 2.10.1.
  - **One refusal's advice on a sites-only dataset.** Where a search refuses the INDELS index of
    a sites-only dataset (the mega) whose fake-indel genome is not in place while its VCFs are,
    the refusal says to remove that index and the dataset's enriched genome and to build them
    again with `build-index-only`, which refuses a sites-only dataset: following it loses the
    kit's enriched genome. Put the kit back instead, or build it again with
    `seq_script/merge_panels/mega_rebuild.sh` (`docs/TROUBLESHOOTING.md` §12).

- **The `Observed` column of a population-level row of two or more variants says what the
  carrier gate found, in place of `N carriers (>=1 of K vars, poss. chimera)`.** The row's
  carriers are those of any of its variants, so the cell could not say whether anyone carries
  them together, and "chimera" named a guess. Where the gate checked the row, the cell gives the
  tier of its highest-CFD alignment: `together on N of H <panel> haplotypes` or `carried
  together by N <panel> samples, phase not known` (A); `not together on any of H <panel>
  haplotypes (expected E)`, the same with `; too rare to tell`, or `all N <panel> haplotypes
  carrying them together have an indel in the target` (C1); `not checked: K of N variants not
  in <panel>`, with the variants' frequency product and rarest frequency against the bound where
  the dataset gives them (C2); `the same CFD on N of H <panel> haplotypes, which carry <variants>`
  where a haplotype reaches the row's CFD without every variant (A). A sites-only panel's row,
  `putative` up to 2.8.1, reads so with
  `--prioritize-observed`. A row of one variant reads its carriers as before, unless every
  haplotype carrying it has an indel that takes the target's bases off it, when it reads `all N
  <panel> haplotypes carrying it have an indel in the target` (C1, ranked after the others as
  well: 172 rows of the genome-wide run, 13 of mega chr22). A per-sample row, and the rows of a
  search the gate did not check (or of a 2.8.1 search, read again), read as before. The report's
  legend, the inputs card, README and METHODS list the labels. Covered by
  `PostProcess/test_haplotype_prioritizer.py`.
- **`publish-index` uploads a variant index's phased indel genotypes on their own too**
  (`indexes/indel_genotypes_<vcf>.tar.gz`, beside `genotypes_<vcf>.tar.gz`; they stay in the
  index's archive as well), for `download --what genotype-oracle`, which installs them without
  the index. Covered by `PostProcess/test_haplotype_prioritizer.py`.
- **`CRISPRME_IUPAC_CAP` counts bits, log2 of the sequences a window spells, where it counted the
  window's ambiguous columns.** Above it a `--per-sample` search of an index without the dict-less
  tiers reports a window by the haplotypes its carriers have, read from the dictionaries as the
  tiers' path reads them (Fixed: the entry on an index without the dict-less tiers), instead of
  every combination of its
  alleles (a population-level search reports every window by its greedy worst-case alignment, as
  before), and every path lists the window in `high_variant_density_regions.bed`. The default, 10,
  caps a window of two-allele columns where the count of columns did, so that on an index whose
  windows hold no other variant column the unit changes nothing: on the published HGDP + 1000
  Genomes index, whose chr22 holds no three-allele column, the README guide's searches of chr22 list
  the same 565 windows over the cap as with 2.8.1 (8,155 lines, per sample and population-level,
  in the BED's form of one line per raw target, now one a window: the per-window BED entry under
  Changed), the notes giving the windows' sequences (and per sample no greedy worst case: Fixed,
  below); their
  rows differ from 2.8.1's otherwise only as entries under Fixed say: the order of their rsID and AF
  lists; per sample, the carriers whose haplotype holds an indel in the target, whom a SNP row no
  longer names (3 of the 1,574 rows gone, 4 changed); in both modes the 4 rows that started on a
  base an insertion adds, at its anchor now, one of them (chr22:21052642 (−)) an alternative
  alignment of the row at 21052638 (−) (1,570 rows per sample, 2,197 population-level, against
  2.8.1's 1,574 and 2,198), and one row's `Variant_info_spacer+PAM` and one's `PAM_creation`
  (population-level also two CRISPR-Bulge scores in their last digit, scored in another batch). A
  three-allele column weighs 1.58 bits and a four-allele one 2, where each counted 1: coding every
  allele of a split site makes them common, and the immunoglobulin loci explode (on chr22 of HGDP +
  1000 Genomes, five guides' variant search returns 4,372,248 raw targets with CRISPRitz 2.10.0,
  96.6% of them in IGL, where 2.9.1 returned 206,883), which the count of columns could not see. A
  VCF line that lists several ALTs writes a three-allele column with any release: on a small genome
  whose phased VCF has seven such lines in one window of the README guide (3^7 = 2^11.09 sequences),
  2.8.1 listed the window nowhere; it is listed now, and under `--per-sample` an index built without
  `--samplesID` reports it by the haplotypes its carriers have, as one with the tiers does (that
  entry under Fixed, whose test of the cap counts bits as this one does). `-1` still
  disables the cap; a hyperdense window is listed all the same.

- **SpCas9 NRR (`NAA`, `NAG`, `NGA`, `NGG`) is the default PAM and index; it was NRG (`NAG`,
  `NGG`).** The broadest SpCas9 screen of the three published ones, and the one recommended for an
  IND package: an NRR search also reports the `NGA` and `NAA` sites, and the variant-created ones,
  that an NRG search leaves out, as NRG reports the `NAG` ones NGG leaves out. The PAM file
  `PAMs/20bp-NRR-SpCas9.txt` ships with CRISPRme, and a download of the PAM files (`download --what
  pams`, and so `--what all`) installs it where the data repo has none (the repo's `pams/` held the
  NRG, NGG and PAM-less files alone until the release uploaded the index set's PAM files,
  `20bp-NRR-SpCas9.txt` among them). The web form selects it when it is installed (then NRG, then
  NGG, as before), `download --what all` fetches the reference index `20-NRR_3_hg38` (2.8.1's
  `NRR_3_hg38` where it cannot), and every surface that names the recommended index names
  `20-NRR_3_hg38+hg38_HGDP1kGP` (and its HPRC and mega panels; 2.8.1's archive was
  `NRR_3_hg38+hg38_HGDP1kGP`): the README's and the website's commands, the one-click installers
  (`docs/install.sh`, `docs/install.ps1`), the Docker Quickstart, the web user guide, the CLI guide,
  PRECOMPUTED_INDEXES, METHODS, the Hugging Face cards, RELEASE_CHECKLIST's default-index gate, the
  help of `download`, `setup` and `complete-test`, complete-test's advice when no index is
  installed, the advice of a search and of the report to download a tiered index, and the notes of
  the panel build recipes (`seq_script/merge_panels/`) and of the paper's dataset table.
  complete-test's smoke searches a PAM-less 8-nt-flank index for NRR (it searched it for NRG). The
  NRG and NGG indexes stay published and searchable. What it costs: the default install is a ~70 GB
  download (it was ~45 GB) and takes ~150 GB on disk (it took ~98 GB), with a peak of about 160 GB
  while the archives unpack, so every surface that sizes it (the installers, the README, the
  website, the Quickstart, TROUBLESHOOTING, DATA_LAYOUT, install/README) asks for ~200 GB free (it
  asked for ~150 GB); a reference-only setup takes ~44 GB (it took ~25 GB), and the README, the
  website, the Quickstart and DATA_LAYOUT ask for ~65 GB free while it unpacks. Measured with
  2.8.1's NRR archives (150,048,109,201 bytes installed: indexes 94.2 GB, `Dictionaries/` 52.4 GB,
  genome 3.3 GB; a peak of 161 GB), and with 2.10.0's, from the Hub on 2026-11-18, as `download`
  installs them (a 71.46 GB download, 153.39 GB installed: indexes 96.69 GB, `Dictionaries/` 53.30
  GB, genome 3.27 GB; a peak of 159.25 GB; reference-only 21.33 and 44.14 GB, a peak of 64.30
  GB). A genome-wide search with NRR takes longer than with NRG, at about the
  same memory, on the indexes built again for 2.10.0 (the release's gates): `ACTGAAATCTGTAAGCAGGC`
  on HGDP + 1000 Genomes per sample, 4 mismatches + 1 + 1 bulge, 32 threads, 1.57 times NRG's time
  (2 h 19 min against 1 h 29 min), its memory summed over the run's processes 8% higher (110.5
  against 102.3 GiB); the README guide on 16 threads 1.96 times (4 h 16 min against 2 h 11 min, on a
  shared node), at 58.6 against 57.9 GiB; on chr22, 8 threads, 1.31 times NRG's time per sample and,
  in the largest process, 1.86 times its memory (9.54 against 5.14 GiB). (2.8.1's NRR took 2 h 26
  min against 1 h 14 min, 32 threads, at 66 GB against NRG's 82 GB summed.) Covered by
  `PostProcess/test_defaults_and_index_flex.py`.
- **`--prune-pam` no longer needs `--index-path`**, and a search passes it by itself (see Added).
  The refusals that told a user to run again with `--prune-pam --index-path` now say, where the
  engine cannot prune, that an index serves the search pruned and the installed CRISPRitz cannot do
  it; the advice to run without `--index-path` no longer says to drop `--prune-pam` too. The
  warning of an all-`N` index built before CRISPRitz 2.9.1, which holds no target whose flank has
  an `N`, said to "search without `--prune-pam` and `--index-path`, which builds a dedicated
  index": such a search now prunes by itself from that very index and builds none, so the advice
  led back to the same warning. It names the two routes that serve the search whole: the index
  built again, or a dedicated index of the PAM beside it, which a search takes first. And the NOTE
  of a search that prunes by itself offers a published index "if it is published", as the refusals
  do — none is published for a genome of one's own, or for `TTTV`, `NGA` and most other PAMs.
  On a 30 kb genome whose `20-NNNN_2_gn` was built before an N run was put into it, the search
  the older advice named — no `--prune-pam`, no `--index-path` — takes that same index, pruned
  by itself, and builds none (`genome_library` holds `20-NNNN_2_gn` alone after it), in 27 s
  with nothing on stderr.
- **An index is named for its guide length and the side of its PAM.** `<PAM>_<N>_<genome>`
  says neither, so a 3′ and a 5′ build of one motif, or builds for two guide lengths (Cas12a
  `TTTV` at 20 and 23 nt, as the rebuild adds), took one name, and the second build stopped on
  the first ("... is already there ... The index for that PAM file has the same name: build it in
  another working directory (--path)"), as a search did. `build-index-only` and a search now
  build an index under a name that carries both, in the order of the target on the strand:
  `20-NRR_3_hg38` for a 20-nt guide and a 3′ PAM, `TTTV-23_3_hg38` for a 5′ PAM and a 23-nt
  guide, the variant index (`20-NRR_3_hg38+hg38_HGDP1kGP`) and its INDELS index
  (`<name>_INDELS`) too. The engine writes the older name, in a build folder (a search's in the
  index's build lock), and the index is renamed into place: an index of the older name in place
  is never touched (in place, the engine removed a folder of the name it writes before writing
  it). Every reader takes both forms (the search script, `crisprme.py`, the web form, `download`
  and its router, which reads a PAM-less name's flank in either form, `publish-index`'s
  manifest, complete-test, the index coverage, FASTA-header and N-flank checks): an index of the
  new form only for a search of the side its name says, which records the side as a `.pam_build`
  does, ahead of one (such an index needs none, at any flank width), and of one index under both
  names, the newer one. An index of the older name (every one published so far, or built by an
  earlier release) is used as before. `build-index-only` keeps one in place that is the index it
  builds (its `.bin` files built for the PAM file's guide length, its `.pam_build` recording that
  side, or none: a dedicated index, an all-`N` one for a 5′ file, or one at the published widths,
  3 and 8), and builds beside one that records another, saying so (`.../NNNN_2_hg38 is an index
  for a PAM on the 3' side of the guide (as its .pam_build records): it is left as it is, and
  this index is built beside it, as NNNN-20_2_hg38.`). An unrecorded all-`N` one of another
  width, for a 3′ file, is refused as before, the ERROR now naming the `mv` to each side's name,
  which records it; so is a folder of the new name that its trees or its record contradict, with
  the name of what it is. A search's refusal of an unrecorded index for a 5′ PAM names that `mv`
  too (it said to run `build-index-only` with that file, which still records it). An index is
  published under its folder's name, so one built by this release under the new one. An earlier
  release does not read the new form, and builds its own. The documented builds and publishes name
  the folder a build writes: PRECOMPUTED_INDEXES' dict-less flow, which the rebuild follows, said
  that its build wrote `NRR_3_hg38+hg38_HGDP1kGP`, and its `publish-index` of that folder stopped
  on `Index directory ... does not exist`, and the release checklist's build said
  `NNN_3_hg38+hg38_HGDP1kGP`; the panel recipes (`seq_script/merge_panels/`) print the index their
  build wrote, of either form, as the CRISPRme they run names it, and the mega INDELS recipe's
  stop on an unexpected name says which to set (`20-NRG_3` from 2.10.0 on). On chr22 with HGDP +
  1000 Genomes, the documented build wrote `20-NRR_3_hg38`, `20-NRR_3_hg38+hg38_HGDP1kGP` and its
  `_INDELS`, with nothing on stderr; the documented `publish-index` of the variant one went past
  its folder to the token it asks for (none was given), where the older name stops on the missing
  folder; the HGDP + 1000 Genomes recipe's lines after its build printed that folder; and the
  page's search under `--index-path` took both indexes. Covered by
  `PostProcess/test_build_index_only_atomic.py` (both sides and two guide lengths built in one
  library, the variant and INDELS indexes too, an index of the older name kept or built beside,
  each refusal and its `mv`), `test_index_resolution.py` (a search builds its own under the new
  name beside an index of the older name for the other side or another guide length, which it
  stopped on), `test_defaults_and_index_flex.py` (every reader takes both forms alike; every
  documented build and publish names the folder of its build, and each recipe prints the one its
  build wrote) and, through
  the real engine, `check_index_flex.py`: the 3′ and 5′ `NNNN` indexes, and the 20- and 23-nt
  `NGG` ones with their variant and INDELS indexes, built in one library, each searched with the
  results of that index alone, byte for byte; an index under the older name gives the same
  results; a 5′ build beside a 3′ index of the older name, each side's search taking its own; one
  named for a 5′ PAM is not taken for a 3′ search; and a PAM-less index named for its side with no
  `.pam_build` serves a search of that side (a 3′ one of width 4 an `NGG` search, pruned; a 5′ one
  a 5′ PAM of its width).
- **The HPRC panel is built from HPRC release 2's Minigraph-Cactus graph v2.1, where 2.8.1's was
  built from v2.0** (Luca, 2026-11-13). `20-NRR_3_hg38+hg38_HPRC` is built from
  `hprc-v2.1-mc-grch38.wave.vcf.gz`, HPRC's VCF of the graph on GRCh38 decomposed with `vcfwave`
  (in `pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/` of HPRC's S3 bucket
  `human-pangenomics`; 2,291,014,302 bytes, md5 `63cc82deb0e010ab98719a9e31dfa352`, its S3
  multipart ETag `3e33ef1c419591a0774722d0ca9e10c5-274` recomputed from the file and equal), split
  per chromosome as 2.8.1's input of v2.0 was (`bcftools view --regions <chr>`, then `tabix`; the
  commands are in `docs/PRECOMPUTED_INDEXES.md`, and the 48 files' SHA-256 in
  `docs/INDEX_PROVENANCE.md`), and `seq_script/merge_panels/hprc_build.sh` reads it as it read
  v2.0. Why: v2.1 is HPRC's current release of the graph, which, HPRC says,
  fixes the start positions of the mitochondrial sequences and orders the minigraph construction
  per chromosome, from nearly the same assemblies, and HPRC advises using it unless v2.0's results
  must be reproduced; the index set is built again for 2.10.0 anyway. HPRC's L95 VCF,
  experimental, is not used. What changes, measured against v2.0 (the files 2.8.1's HPRC indexes
  were built from):
  - The same 232 samples (231 individuals and CHM13) in the same order, so the panel's samplesID is
    the same, byte for byte; the same 194 contigs in the header, and the same `INFO` and `FORMAT`
    fields; `FILTER` `.` throughout; no REF or ALT in lower case and no haploid genotype, in either.
  - On chr1-22, X and Y, 42,417,050 records against 42,056,098 (+0.86%). The gain lies in
    centromeric, pericentromeric, acrocentric and segmental-duplication regions (chr1 at 143-145
    Mb, chr16 at 35 Mb, chr9 at 67 Mb, chr22 at 10-13 Mb, among others), where fewer haplotypes
    align: the records whose `AN` is below 232, half the panel's 464 alleles, rise from 605,349 to
    769,017, and a frequency there is one of fewer haplotypes. v2.1 also has records on chrM and
    on 32 random and unplaced contigs, which the panel, built on chr1-22, X and Y, does not read.
  - Normalised as the recipe normalises it, the panel's registry holds 36,719,470
    single-base SNV records and its indel log 12,361,907 indels, against 36,554,875 and
    12,103,264 from v2.0 under the same rules of 2.10.0 (2.8.1's index holds 36,307,866 and
    12,103,264). Of the SNV alleles, 35,980,089 are in both, 574,786 in v2.0 alone and 739,381
    in v2.1 alone, and 248,921 of those in both move their frequency by more than 0.05 (107,047
    by more than 0.20); of the distinct indels of the log, 10,174,897 are in both, 1,917,083 in
    v2.0 alone and 2,179,909 in v2.1 alone, about 17%. The normalised input holds 37,546 indels
    written in lower case (v2.0's, 108,178), which CRISPRitz 2.10.0 reads in upper case.
  - So an HPRC search of 2.10.0 differs from one of 2.8.1 by its data too, not by the code alone,
    and its rows are not to be compared one for one with those of 2.8.1's HPRC indexes.
    `download --what vcf --dataset hg38_HPRC` fetches 2.8.1's input of v2.0 from
    `lucapinello/crisprme-data`; the publish of the rebuild hosts the normalised VCFs of v2.1
    that the index reads, with its kit (`build-inputs/hg38_HPRC/` of
    `lucapinello/crisprme_plus_indices`).
  - Elsewhere in this release's notes, a figure of HPRC chr22 that names no version is v2.0's:
    the development of 2.10.0 measured it on v2.0, before this change, as METHODS says of its
    own figures.
- **Code that did nothing is gone.** `PostProcess/pool_search_indels.py` drops `_index_pam`, a
  helper nothing called; the results page's sample tab no longer computes paths it never reads;
  and `remove_contiguous_samples.py` reads a variant token as an indel's in one place, for the
  representative's tie-break and the carrier resolution alike.
- **Alignments that start on bases of one insertion share its anchor, and the merge takes
  them for alignments of one site** (follows from the placement of such a row at its
  insertion's anchor, under Fixed; both modes).
  - Each such row now starts at the insertion's anchor, so alignments that start on different
    bases one insertion adds have one start and one cluster position. The merge takes a guide's
    rows on one chromosome for one site while the cluster position of each (its start, less its
    RNA bulges and plus its DNA bulges on the + strand with a 3′ PAM and on the − strand with a 5′
    one) is within `--merge` bases (3 by default) of the one before, on either strand and whatever
    their bases, keeps one of them as the site's row and lists the others as its alternative
    alignments; the rows that start inside an insertion at one anchor are placed together, as one
    unit, which joins one site and chains none, but for those of a target that has an alignment
    starting on a reference base, which go with it (below). These alignments are now one site,
    and that site can also join the site of a reference or SNP row that starts near the anchor.
    README guide, HGDP + 1000 Genomes:
    chr22:21052642 (−) of 2.8.1, a CFD-0 alignment of T>TCACC at 21052640, 4 bases from the
    reference row at 21052638 (−), is now 21052639, one of that row's alternative alignments, and
    the reference row's `Other_motifs` goes 2 → 3 (per-sample, 2 again with the SNP-row fix below,
    which takes off that site's SNP-only alternative alignment; a population-level run, which that
    fix leaves alone, keeps 3).
  - **The unit of an insertion's rows.** Such a row starts up to the insertion's length before
    where 2.8.1 placed it. Chained like any other row, it can stand between two sites 2.8.1 kept
    apart and join them, the weaker one's row leaving the integrated results for the other's
    alternative alignments (on `hg38_mega` chr22, population-level: chr22:36,838,374 (+) of
    VEGFA site 3, a deletion row of CFD 0.004, and chr22:47,379,217 (+) of EMX1, CFD 0.003,
    through the insertion rows chr22_36838378_A_ATGTG... and chr22_47379212_A_AGGAGG... and two
    more at their anchors). Placed one by one, each by its own cluster position, such rows can
    split one target: its alignments before one PAM with different bulges have different cluster
    positions, so with a site on either side the plain alignment joins one and its bulged
    alignment the other, and the fold, which works within a site, writes both (chr22:45,890,432
    (+) of VEGFA site 3 on HGDP + 1000 Genomes, CFD 0.179 and 0.172). So the merge
    (`remove_contiguous_samples.py`) chains the other rows, and places the rows that start
    inside an insertion at one anchor together, as one unit: it joins the site whose rows lie
    within `--merge` bases of its rows' cluster positions -- of two, the one nearer its place on
    the haplotype, the next on a tie, where 2.8.1 had it --, or, with none, is a site of its own
    with the other such units within `--merge` bases; it chains no two sites. A unit is made of
    whole targets: a target that also has an alignment starting on a reference base (the anchor
    base, or one before it, with DNA bulges) is placed by that alignment, a row of the chain at
    the target's place on the haplotype, and its alignments inside the insertion go with it,
    where 2.8.1 placed them all (held in the unit, they could go to the site before it while that
    alignment opened the site after it, two rows of one target). The rows are read in the order
    of their place in the chain (a unit's at its anchor) through a window of the input's largest
    bulge shift, so a unit's rows are all in when it is placed and a target's alignments inside
    the insertion, which reach the merge before its alignment on a reference base, are in when
    that comes, and the clusters do not depend on the order of the rows of one cluster position,
    which the three merges sort differently. A fuzz of the clusters of real rows drawn from a
    model of targets (a random reference and insertions, every bulged alignment of each target as
    the indel post-analysis writes it; 1 + 1 to 3 + 3 bulges, `--merge` 0 to 6) finds every target
    in one cluster, the clusters independent of that order, and, outside the units, the plain
    chain of the targets' places, in 20,000 trials (`test_representative_tiebreak.py` runs 600 of
    them); its random bases fix each target's place, and a trial in a repeat, whose rows the merge
    reads at other places than the model's, is skipped (none of the 20,000 was). In a tandem
    repeat that a target lies wholly in, its alignments can still go to two clusters and the
    target be written twice (a known limit, METHODS "Known limits of 2.10.0"; under Changed).
  - **What the unit changes.** On `hg38_mega` chr22, population-level (five guides, NRG, 4
    mismatches and 1 + 1 bulges, the sites-only density guard off), the merge writes 89 rows more
    than chaining these rows like any other row would, and none fewer: 88 at starts where that chain
    writes none -- the two sites above and 28 more where CRISPRme 2.8.1 wrote a site, 34 sites of
    2.8.1 that start inside an insertion, now at its anchor, and 24 sites that rows inside an
    insertion joined to a neighbour with 2.8.1's merge too (chr22:22,585,904 (−) of EMX1, CFD 0.317,
    eight bases from the chr22:22,585,896 site of the same CFD, among them) -- and an insertion's
    row at chr22:24,800,533 (+) of VEGFA site 3, which joins the site after it, no farther from its
    targets' place on the haplotype, while the site before it has a reference row starting at that
    base (two rows with one start, each another target). No two written rows are alignments of one
    target (each row's PAM placed on the haplotype of its variants, in each of the three views); 22
    lie within `--merge` bases of a neighbour's, each an insertion's row beside a site it does not
    chain. On the repeat-rich gate runs (HGDP + 1000 Genomes chr22, the three guides, NRG, 4
    mismatches and 1 + 1 bulges) it writes 11 rows more population-level and 12 per sample than that
    chain, and none fewer; each target is one row (chr22:45,890,432 (+) and chr22:39,091,378 (+)
    among them), chr22:38,937,540 (+) of VEGFA site 3, a SNP row of CFD 0.134 that an insertion's
    rows had joined to a deletion row's site six bases before, leads a site of its own, and 5 and 6
    pairs of rows lie within `--merge` bases of each other, each an insertion's row at its anchor
    beside a site it does not chain. A search of seven guides at 4 mismatches and 2 + 2 bulges (1000
    Genomes chr22, NGG, population-level) writes 54,430 rows, no target twice. The real-data check
    passes the repeat-rich runs (0 gating findings). Its cluster chain is the chain of every row, a
    superset of the merge's around such rows, so it can take the row within `--merge` bases of a
    target for the target's cluster's: a target whose near rows are not as good as it, one of them
    starting inside an insertion (its first base one the insertion adds, read from the row's own
    target on the haplotype of its variants), is `limit-insertion-site` (non-gating) where the chain
    of every row reaches a row that is, and a miss where it does not; a near row that names an
    insertion and starts on a reference base the merge chains like any other, and it is a miss.
    Covered by `PostProcess/test_representative_tiebreak.py` (one target's plain and DNA- or
    RNA-bulge alignments between two sites one row; an insertion's rows with no site near a site of
    their own; the clusters the same in any order of one cluster position) and
    `test_check_indel_rows.py`.
  - Within a site, the alignments that name the same variants with the same carriers are one
    entry, the best: one target's alignments with different bulges, as on every row. The merge
    compares indel rows there at their cluster position on the haplotype carrying the indel,
    which on a row that starts inside an insertion is past the anchor by the rank of its first
    base among the inserted ones, read from the row's bases. Alignments whose cluster positions
    on that haplotype differ are other targets of it, as many bases apart as 2.8.1 placed them,
    so each is listed, as the site's row or one of its alternative alignments (compared at the
    anchor, all but the best of those that start inside one insertion would leave both tables);
    one target's alignments with different bulges before one PAM still fold into the best, also
    when they start on different bases of one insertion. Two copies of one target inside an
    insertion (a repeat it holds) make the same row at the anchor, its bases, REF alignment and
    variants the same, and that row is listed once, with the carriers of both, where 2.8.1
    listed each copy at its own start (its `PAM_creation` is created when either copy's PAM
    is, below); a bulged alignment of the second copy, which 2.8.1 folded into that copy's
    row, has no row of its own copy left to fold into and is listed as one of the site's
    alternative alignments (in the SNP+indel oracle's X2, the second copy's DNA-bulge
    alignment). TRAC guide (CTCTCAGCTGGTACACGGCA), HGDP + 1000 Genomes, per-sample:
    two alleles of chr22:50193929 that insert 96 bases, a 48-base unit twice, with one carrier
    each, hold the CFD-0 alignment CTACTCAGgaGGgACA-GGCtGAG (−) in both copies; 2.8.1 listed it
    at 50193950 and 50193998, 2.10.0 once per allele at 50193928, so the insertion's 2 rows and
    7 alternative alignments of 2.8.1 are 1 row and 6 alternative alignments. Genome-wide,
    2.8.1's tables merged as 2.10.0 merges them: of the alignments that start inside an
    insertion, the highest-CFD ones, 5 of 371 (229 rows and 142 alternative alignments) are
    such a second copy in the README search per-sample, 1 of 228 rows population-level and 22
    of 444 (251 and 193) with the TRAC guide per-sample, all at CFD 0.004 or less; per-sample,
    every other one is still listed, as a row or an alternative alignment.
  - Cost: the merge reads a row's place on the haplotype once per target, REF alignment, start
    and variants, and cuts the haplotype from the indel's ALT in slices, so a long insertion
    adds no step per inserted base. HPRC holds 402 insertions of 53.9 to 54.4 kb at
    chr22:10690626, and the README guide's chr22 search puts 16,058 rows inside them, now all at
    their anchor (2.8.1: at most 760 rows at one cluster position). On that index, the released
    2.8.1 image and 2.10.0's post-analysis on it side by side on one host, per-sample: each of the
    three merges takes 4.4 to 4.6 s against 3.1 to 3.5 s, and the merge step, which is mostly
    sorting, 77 to 80 s against 54 to 56 s (its sorts by cluster position now meet those rows at one
    place: the highest-CFD file, shuffled, sorts in 15.3 s against 9.8 s); population-level 4.6 and
    77 s against 3.4 and 53 s; TRAC guide, per-sample, 3.8 to 4.0 s and 53 s against 3.0 to 3.1 s
    and 50 s. On chr22 of HGDP + 1000 Genomes every merge of the searches below takes under a
    second, as in 2.8.1. Covered by `test_indel_snp_cis` (the sliced reading against the
    base-by-base one on 4,000 random rows; the Python lines it runs do not grow with the insertion)
    and `test_representative_tiebreak` (one target's 20 alignments inside a 54 kb insertion: one
    reading).
  - The same search on chr22, released 2.8.1 image against 2.10.0's post-analysis on it (CRISPRitz
    2.9.1, index format 1) without the SNP-row fix (its entry under Fixed gives the counts
    with it): per-sample, 1,574 → 1,573 integrated rows and 3,756 → 3,757 alternative alignments
    (21052642 joins 21052638's site; that site's two alternative alignments go 1 → 2 and the moved
    row, now one of them, loses `Not_found_in_REF`, its site having a reference row);
    population-level, 2,198 → 2,197 rows (a population-level run writes no alternative alignments).
    NRR, per-sample: 3,987 → 3,985 and 11,581 → 11,583, 21052642 and 33175772 (+), now 33175769,
    joining the reference rows' sites at 21052638 (−) and 33175766 (+), whose `Other_motifs` go 2 →
    3 and 9 → 10, their alternatives' 1 → 2 and 8 → 9. TRAC guide, per-sample: 2,803 → 2,800 and
    7,508 → 7,509. 37564129 (+) and 36738101 (−), now 37564118 and 36738081, join the reference
    rows' sites at 37564117 (+) and 36738082 (−); 49196655 and 49196663 (−), two alleles of one
    insertion, are one site at its anchor, 49196609; an alternative alignment of 49196601 (−) that
    starts inside another insertion is now the row of a site of its own, at that one's anchor,
    49196564; and 50193998 (−) is a second copy (above).
  - The outputs built from the rows follow these changes and the fixes below: the summaries by
    guide and by sample, the report (its counts and top-1000 tables),
    `observed_haplotypes_raw`, the per-site `observed_haplotypes.tsv` (in the report's zip,
    `data/observed_haplotypes.tsv`) and the plots, and the companions that give a row's start
    (`offtarget_start`): the SNP+indel co-occurrence companion (`*.indel_snp_cooc.tsv`) and, on
    a sites-only (mega) index, the per-dataset indel frequency companion (`*.indel_af.tsv`).
    NRG per-sample, without the SNP-row fix: the 1,292 samples listed on 21052642 count one
    target and one created PAM fewer (the row joined 21052638's site, and its PAM is not
    created, below), and the other 2,799 samples one target fewer in their population or
    super-population; the co-occurrence companions and `observed_haplotypes.tsv` of the chr22
    searches above are unchanged (with the SNP-row fix below, `observed_haplotypes.tsv`, and
    with the TRAC guide the SNP+SNP co-occurrence companion, follow the carriers it takes off).
    In the SNP+indel oracle the 197 co-occurrence lines of Z3, which starts inside an insertion,
    go from 15702, 15703 and 15704 to 15699.
- **The mega's registry and indel frequencies read the records as CRISPRitz 2.10.0's enricher
  reads them.** `build_mega_registry.py` and `build_mega_indel_af.py` read every record of the VCF
  whatever its FILTER, the indel
  frequencies took a `*` over a one-base REF for an indel, and of one REF>ALT on two records the
  registry kept both and the indel frequencies each source's highest. They now read what the
  enricher reads (`build_mega_registry.read_as_enricher`): FILTER `PASS` or `.`; REF and ALT in
  upper case, as CRISPRitz 2.10.0 reads them (see the entry on lower case under Changed); a SNP
  allele is an A, C, G or T over a REF of one base, each ALT of a line with its own frequencies
  and ID (a `*` or an `N` is coded by no one and in no store); an indel-path
  allele is one the enricher windows (an MNV too, none within the window's left flank of the
  chromosome's start, 31 bases with CRISPRitz 2.10.0's window of 30/30, 26 with 2.9.1's 25/27:
  `--log-dir` reads it from the indel log the build wrote, as `mega_rebuild.sh` runs it, and a
  run without it takes 26, so a direct run on a build of CRISPRitz 2.10.0 needs `--log-dir`, and
  `verify_mega_chrom.py` its `--log`); one REF>ALT on
  two records is one allele with the frequencies of the more frequent record (the higher
  `INFO/AF`, a missing one counting 0; on a tie, the earlier), as the enricher merges two SNP
  records of one allele in its dictionaries (it gives each indel record a window and a log row of
  its own: the recipe's build input keeps one record of each REF>ALT, above). Every count is
  reported. The registry's manifest says which records it holds (`vcf_records`). On the rebuilt
  chr22 the registry holds 759,909 SNP alleles, all of them the genome's, where the shipped one
  held 838,025 (78,116 outside PASS). Covered by `PostProcess/test_build_mega_registry.py`,
  `test_build_mega_indel_af.py` and `test_site_alleles.py`.

- **`<out>.high_variant_density_regions.bed` holds one line a dense window, written before the
  pre-check.** It held a line per raw target in a dense window, so a window had one line per
  alignment (756,551 lines, 2.2 GB, for chr22's 7,493 windows in the README guide's per-sample
  search; about 13 GB for IGH alone), and its lines depended on which raw targets the
  post-analysis expanded. It is now read from every raw target of the search before the
  pre-check or the K-skip decide anything, one line a window (start, end, guide; 7,493 lines, 19
  MB, for that search), so it is the same with them on and off, and documents the dense regions.
  Its `samples_with_alt` are the samples whose genotype holds an ALT of the window that its
  letters code (each genotype read against its own ALT's allele index; `.` without genotypes):
  per sample the same samples as before; population-level they were the carriers of the window's
  worst-case alignment only. Of the window's lines the one kept is the one `resultIntegrator`'s
  lookup read first (the smallest by variants, letters, bits and greedy: its letters in the case
  of one alignment), so every row's `High_variant_density_region` note is the one it had, and
  the README guide's searches of chr22 give the same integrated results as before, byte for
  byte. The report's count of dense regions counts windows.
- **Which analysis mode is faster depends on the panel.** `complete-search`'s help and its
  per-sample banner, the web form, README, METHODS and the guides called `--population-level`
  "the fast worst-case screen" for a dense, high-edit or genome-wide search. On the indexes
  CRISPRitz 2.10.0 builds it is not, on a dense panel of many samples: the population-level
  analysis reads no haplotype, so nothing skips its dense windows, and on HGDP + 1000 Genomes
  (4,091 samples) the README guide's population-level search of chr22 took 23 to 32 min against
  8 to 11 min per sample (16 threads, measured during development, on fake-indel windows of
  25/27; on the release's windows of 30/30, 8 threads beside other runs on one node, 1,731 to
  1,839 s against 591 to 614 s). On a small panel it can still be the faster: on HPRC (232
  samples) 9 to 12 min against 14 to 17 min per sample (509 to 532 s against 797 to 811 s on
  30/30), the post-analysis costing about the same in both modes and the per-sample run writing
  more (the alternative alignments, the observed-haplotypes sidecar). Beside mega the two
  measurements part: with HGDP + 1000 Genomes and mega, NRR, 49 to 55 min population-level
  against 96 to 107 min per sample, 54 to 62 min of which the per-sample report, during
  development, before the sites-only density guard (Added), and 2,307 to 2,378 s against 1,003
  to 1,043 s on 30/30, with the guard: per sample is the faster there too. They now say it is a
  resolution choice whose speed depends on the panel, and what the default search costs (README,
  "What the default search costs"; METHODS.md §5).
- **The CRISPR-Bulge scoring of a batch looks its nulled rows up at once.** The scorer writes -1
  for the rows its model cannot score (two bulges, an `N`, more than 24 columns), nearly every
  row of a dense locus (a DNA and an RNA bulge). It looked each row of a batch up in the list of
  the rows to null: about 40 s a batch of 100,000 such rows (one core of a laptop). It holds
  them as a set now, with the same scores (the README guide's population-level search of chr22
  scores 890,496 rows).
- **A per-sample SNP post-analysis reads the phased indel store around each target's span
  once.** It read it once per raw target, a hundred or more of them a dense window: 227 s on
  chr22 and about an hour on IGH for 10,000 to 25,000 distinct spans. Each span is now read once
  (about 4 s on chr22, 27 s on IGH).
- **The website's example report is 2.10.0's.** `docs/example-report.html`, which the website
  links ("See an example report"), is the report 2.10.0 writes for the website's example search
  (`ACTGAAATCTGTAAGCAGGC`, NRG, 4 mismatches + 1 DNA + 1 RNA bulge, per sample over HGDP + 1000
  Genomes), regenerated from a genome-wide search of the indexes of 2.10.0 with the release's
  code: its 183,207 sites are the rows of G5's NRG search (above), byte for byte, its COSMIC
  column is empty in every row (no licence is attested), and its footer names 2.10.0 (it named
  2.8.1).

### Fixed
- **A PUTATIVE carrier is listed for its strongest target where two of the reference-first
  choices score a CFD of 0** (indel and MNV rows, both modes; `indel_snp_cis.worst_case_bases`).
  - A carrier whose genotypes cannot put an allele on the indel's haplotype gets the strongest
    target its own alleles allow (METHODS section 4): the guide's base where it carries it, else
    the bases of the highest CFD. The choice started from the reference-first bases and changed
    one column at a time, keeping a change where the CFD rose. Where two of those bases scored a
    factor of 0 (a G against the guide's C at position 14, a DNA bulge's T at position 5), every
    single change still scored 0, nothing changed, and the carrier was listed for a target of
    CFD 0 that its alleles beat.
  - The release gate's TRAC search (B5: NRG, per sample, 4 + 1 + 1, HGDP + 1000 Genomes) listed
    HG04076 so at chr14:105,863,798 (+), in IGH. Its slot of chr14_105863799_G_GC holds two or
    three ALTs at 15 of the target's positions (split records, each 0|1), so it is resolved
    PUTATIVE. On `CTCT-CAGCTGGTACACGGCANNN` it was listed for `CTCTACcGgTGGTcgACGGC-GAG` (CFD 0)
    where its alleles give `CTCTCCgGaTGGTgtACGGC-GAG` (CFD 0.0009), and on a second alignment for
    CFD 0 against 0.0003. The real-data checker found it: 6 gating `carrier-not-strongest`
    findings in one row block (and 36 at IGH with 4 + 2 + 2, on 2026-11-09).
  - CFD is a product of one factor per column (`bulge_cfd_penalty.column_factor`), so each column
    is now chosen on its own, where every other factor a choice can change is above 0: the other
    columns paired with a guide base hold that base, and the DNA-bulge columns and the PAM are
    chosen first, together. Where no choice scores above 0 they all tie and the reference-first
    order decides, as before; wherever the old passes reached a CFD above 0, the choice is theirs.
    Covered by `test_indel_haplotype_resolution` (B5's alleles, a minimal case and a brute force
    over 600 random targets; 3 of the 4 tests fail on the code before).
  - The release gate's searches B5, B6 and B7, run again with this change on the rebuilt indexes,
    compared file by file: B5 changes HG04076's rows of that cluster only. Its alternative
    alignments at chr14:105,863,796 to 105,863,802 lose 3 rows (its alignments of CFD 0, and one
    whose target string the corrected alignment now holds) and gain 4; 116 more of its rows
    change in the columns of the fewest-mismatches and CRISPR-Bulge blocks, and the cluster's
    other 153 rows only in its count of other alignments (271 to 272; 272 to 273 on the
    integrated row, that row's only change). Every other file is the same, and the real-data
    checker passes it (459 findings, 0 gating). B6 and B7 (HPRC v2.1) write the same tables,
    byte for byte.
  - A sites-only dataset's indel rows take the same choice (with no genotypes to resolve, one
    PUTATIVE row of the strongest target the codes allow), which that comparison did not cover. B8
    (the README guide with NRR, per sample, 4 + 1 + 1, HGDP + 1000 Genomes beside `hg38_mega`), run
    again at gate B's code (72c2c8e, whose run gives gate B's tables byte for byte) and at a640d92
    (this change, the only change of the search between them), in gate B's sandbox and install,
    changes in `hg38_mega`'s alignments alone. 1,055 of its 462,701 integrated rows change: 929 only
    in their count of other alignments, and in 126 a block takes other bases or another alignment
    (where the highest-CFD block keeps its alignment, its CFD rises on 42 rows and falls on none; on
    21 rows it takes another). Its alternative alignments list 8,705 fewer of `hg38_mega`'s
    alignments (13,146 fewer at 2,934 sites, 4,441 more at 1,464; 1,728,090 in all); at every site
    the lines that list carriers (150,638) and the reference lines (1,236,915) are the same in
    number, and one carrier line changes, in its CRISPR-Bulge columns alone (chr3:154,083,765 (−)).
    The real-data checker passes the new tables as it does gate B's: its 23 chromosomes give
    4,899,114 findings, none gating (gate B's: 4,925,229; 26,115 fewer `limit-no-genotypes` notes,
    each a sites-only record's row, whose strings, target and variants are checked), and chr22 with
    completeness 85,647 (86,175); the whole-genome command stops, as on gate B's, at chrY, which
    only `hg38_mega` has a VCF of. B9 (the same search, population-level), run again with this
    release's code, which calls no rule that changes its tables from a640d92's (the indel-row and
    SNP-row entries below), changes the same 1,055 integrated rows, line for line as B8's, and
    writes no alternative alignments; its 23 chromosomes give 41,279 findings, none gating (gate
    B's: 41,271; 8 more `limit-no-genotypes` notes), and chr22 with completeness 715 (712). In both
    searches the carrier gate's table changes in 214 lines of `hg38_mega`'s alignments (tier C2: a
    variant not in the panel) and in the row numbers it gives, where rows of the integrated table
    moved. Of the rest of the gate, run again with this release's code, B1, B3, B12a, B12d, B13a,
    B14a and B14c per sample and B2, B4, B13b, B14b and B14d population-level write gate B's tables,
    byte for byte (E2 and E5 gate E's, but for two annotation columns): this change touches B5, B8
    and B9 alone, and B6, B7, B10 and B11 change by the indel-row and SNP-row entries below.
- **The real-data checker reads a slot's haplotype past a long deletion**
  (`scripts/check_indel_rows.py`). It wrote a haplotype over the target and 2 x its length + 60
  bases either side, and a soundness unit read the VCF over its rows and 1,046 bases either side,
  so a deletion (or any record) whose REF ran past either end cut the haplotype at its junction,
  and a target read through it lacked the bases after it. The release gate's HPRC v2.1 searches
  (B6 and B7: the README guide, NRR, 4 + 1 + 1, both modes) failed so at chr21:37,942,668 (+).
  NA18879's slot of the row's insertion chr21_37942670_T_TAACAGTAGTTTCTCAC also holds a
  2,284-bp deletion (the same graph bubble) from under the target's last base, the PAM's last G,
  and the base after the deletion is a G too: rebuilt from the VCF, the haplotype holds the row's
  23 bases at the row's place, with its 4 mismatches and its DNA and RNA bulge, and METHODS
  section 4 lists such a carrier (a second indel that leaves the bases as they are keeps the
  row, and no row names two indel-path records). The checker found it off its row: 3 gating
  `variant-missing` findings in each search. The window now reaches as far past such a REF as
  past the target, a soundness unit reads past it as completeness did, and the deletions a
  reading from the target's start can lose are counted as before. On the gate's results of B5,
  B6 and B7 this change alone gives the same findings but those 3 in B6 and in B7 (B6 7,857
  findings, 501 gating; B7 3,870 and 277; B5 465 and 6, as before), and one non-gating block
  (chr11:118,727,664 (-) in B6 and B7) names one more of the alleles that overlap its record;
  its chr22 checks are the same, row for row. With the reading of an indel beside a complex
  allele (Added, the real-data checker) as well, B6 gives 7,857 findings and 288 gating, B7
  3,870 and 208: in each, gate B's lines of a carrier listed on a slot whose MNV changes the
  target, and no other. Covered by `test_check_indel_rows` (`ReadPastALongDeletion`; each test
  fails on the code before).
- **A carrier whose haplotype holds an indel target is no longer left off it for a variant past
  the target** (indel rows, both modes; `analisi_indels_NNN._breaking_slots`,
  `indel_snp_cis.target_pairs`).
  - A carrier whose slot also holds a second indel inside an indel target is listed when the
    target's bases are on the slot, read from the target's first base on or up to its last,
    through the indel (METHODS section 4); a way that meets two records of one base, a SNP alt on
    an indel's REF or a call that cannot be put on the slot cannot be read. Each way's slot was
    written over the whole frame with every indel of the way's side, so such a variant anywhere
    there, past the target too, made the way unreadable, though the stretch it reads never
    reaches it.
  - The release gate's genome-wide search of the three repeat-rich guides (B10: VEGFA site 3,
    EMX1 and VEGFA site 1, NRG, 4 + 1 + 1, per sample, HGDP + 1000 Genomes) left 6 carriers so
    off VEGFA site 3's rows, at 6 sites in CA/GT repeats: the real-data checker's 39 gating
    `carrier-missing` findings (chr10:63,652,969 (−) HG02006, chr10:132,881,999 (+) HGDP00290,
    chr11:127,948,555 (+) HGDP01255 and HGDP00973, chr5:141,655,179 and 141,655,180 (−)
    HGDP00478, chr5:146,361,254 (+) HG03120). Rebuilt from the VCF, each slot holds its row's
    target at the row's start, through a second indel that leaves the target's bases as they are:
    an insertion whose first 1 to 5 bases are the target's last, those the repeat goes on with, or
    a repeat unit deleted 2 to 5 bases from an end of the target, but on HGDP00478's rows of
    141,655,182 TAC>T, where it is 141,655,188's deletion of 37 bases, (AC)13 and an 11-base
    linker, which starts after the target's sixth or seventh base on the + strand, runs past its
    reference end and joins two AC runs. The way from the first base on met two records of one
    base 2 to 41 bases past the target (for HG03120, 146,361,314 GGGA>G and 146,361,315 GGA>G on
    its slot), and the way up to the last base, which reaches no variant past the target, does not
    find the target's bases through the indel.
  - The slot is now written without the variants it cannot be written with, and a way is
    unreadable only where it reaches a base of one's REF: a base of its stretch on the slot, or
    of the target on the window, whose bases it reads with the slot's own alleles. A way that
    read before reads the same, so the change only keeps carriers; one whose target holds such
    a variant on the window stays off (HGDP01092 on chr1:7,231,326 (+): 7,231,350 T>A and
    T>TGTGTGTGTGA on its slot). Covered by `test_indel_haplotype_resolution`
    (`AVariantPastTheStretch`, the analyzer's own `_breaking_slots` on HG03120's, HGDP00478's
    and HGDP01092's slots) and `test_indel_overlaid_rows` (site AF, end to end); 7 of their 10
    new tests fail on the code before.
  - On the release gate (each search it touches run again at a640d92 and with the change, in gate
    B's sandbox and install; a640d92's runs give gate B's tables byte for byte): B10 lists 9 more
    carriers on 34 alignments of VEGFA site 3 at 8 sites, and with the checker's change below its
    genome-wide check counts 590,939 findings, none gating (45 before). The 6 above and SS6004469
    are each rebuilt from the VCF holding the alignment's target at its start. HG00881's slot
    holds the bases of its row, chr2:2,873,200 (+), at the row's start through a second insertion,
    2,873,216 T>TGA, which pushes the row's 2,873,218 T>A out of them: the limit of two indels on
    one haplotype (METHODS section 10), which the checker counts as `limit-two-indels`. HG03765,
    on chr13:72,892,782 (−), has a slot phased with nine alleles of the row's own position
    72,892,785 (eight insertions, the row's among them, and TAC>T) and with 72,892,787 C>CAG, so
    that slot has no one sequence in the VCF there and the target is on it only where the row's
    allele is the one kept: it is listed as METHODS section 4 lists a slot phased with another
    allele at the indel's own position, a phasing artefact, and the checker counts it as
    `limit-overlapping-records`. Around these listings the tables move as they do for any change
    of a site's rows, and no carrier leaves a site's listing: two alignments of one allele fold
    into one entry or stop doing so as their carrier sets meet or part (chr13:72,892,782 (−));
    SS6004469's alignment takes the fewest-mismatches and CRISPR-Bulge columns of a row from a
    SNP's, whose carriers the row and the alternative alignments still list (chr2:186,127,481
    (−)); and CRISPR-Bulge scores of chr2's other rows, read in another batch, move in their fifth
    or sixth digit, which swaps two near-ties of the highest-CRISPR-Bulge column (EMX1 at
    chr2:231,580,553 (+), VEGFA site 3 at chr2:222,776,092 (−)). B11, the same guides
    population-level (no alternative alignments), changes in those chr2 rows alone, and its checks
    pass as before (14,124 findings, one more non-gating). B6 and B7 (HPRC v2.1) list HG02015 on
    one more row, chrY:22,614,199 (−) of chrY_22614210_ACTGTGGCT_A: its slot also holds MNVs
    inside the target, which no store CRISPRme reads holds (22,614,202 GGCTG>ACTGT), and the
    checker counts the listing in its MNV class, 3 more lines in each (291 and 211, the known
    limit `limit-indel-row-mnv`, which does not gate: Changed, the known limits). The
    rest of the gate (B1 to B5, B8, B9, B12a, B12d, B13, B14, E2, E5) calls the rule 86,538 times
    with the same result each time, so their tables are a640d92's.
- **The real-data checker reads a slot up to where the target's last base stood when a second
  indel deletes it** (`scripts/check_indel_rows.py`, `reading_holds`). CRISPRme reads a slot
  that holds a second indel inside the target from the place of the target's first base on, or
  up to the place of its last base, and where the slot's own second indel deletes the base at
  that place, from where the base stood on or up to where it stood
  (`indel_snp_cis.target_pairs`). The checker's reading of that rule looked for the base itself,
  found no way, took the rule to leave the carrier off, and failed the listing. B10 lists
  HGDP00655 on chr1:21,194,250 and 21,194,251 (+) of 21,194,271 GTGT>G, whose slot also holds
  21,194,269 GT>G inside the target and 21,194,275 GGT>G, which deletes its last base (HG01432
  likewise on chr16:74,355,612 and 74,355,613 (+)): rebuilt from the VCF, the slot holds the
  row's bases two bases before the row, through both deletions, so its own target needs two
  indel-path records and the carrier is the known limit of two indels on one haplotype
  (METHODS section 10). The checker counted 6 gating `variant-missing` findings; it now counts
  them `limit-two-indels`. Run on the 88 checks of gate B's searches, the change alone gives
  the same findings, line for line, but those 6 (B10: 590,981 findings, 39 gating). Covered by
  `test_check_indel_rows` (`ReadUpToWhereTheLastBaseStood`; both tests fail on the code
  before).
- **A per-sample SNP row's carrier is no longer left off it for a variant past the bases its reading
  compares** (`new_simple_analysis._snp_slot_verdict`, `indel_snp_cis.snp_target_held`; the SNP-row
  form of the indel-row fix above).
  - The rule that takes off a per-sample SNP row a carrier whose haplotype holding its SNPs also
    holds an indel that changes the target keeps one whose own bases, read from the target's first
    base on or up to its last, are still the target's (a repeat unit gained or lost at the edge); a
    reading that meets a variant the haplotype cannot be written with (an indel whose call cannot be
    put on its slot, two records of one base, a SNP alt on an indel's REF) cannot be read. Each
    reading wrote the haplotype over the whole frame with every indel of its side, so such a variant
    past the target, which its stretch never reaches, stopped it, as on an indel row before the fix
    above, and a carrier whose bases are the target's left the row.
  - The haplotype is now written without those variants, and a reading cannot be read only where the
    bases it compares (its stretch on the haplotype and the target's span) reach one
    (`target_pairs`' `avoid`); a reading that held before reads as it did, so the change only keeps
    carriers. The real-data checker's SNP-row report reads a slot so too (`snp_row_keeps`).
  - On the release gate, each per-sample search was run again with the change and an analysis that
    also calls the old rule on every SNP-row verdict and logs the calls that differ (gate B's
    sandbox and install). Of about 218 million verdicts, 3,794 differ: 165 distinct (target,
    carrier, haplotype, variant set) calls by 47 samples, some of them met by several
    searches, every one a carrier kept that the old rule dropped. By search: B10 (the three
    repeat-rich guides) 157 of 190,443,762 verdicts, B1 (the README guide with NRR) 5 of
    5,526,903, B8 (the same beside the mega) the same 5 of 5,522,125, B3 (with NRG) the same
    5, B5 (TRAC) 6, B13a (CEP290) 2, E2 and E5 (the ACTGA guide through the general index) the
    same 7, B6 (HPRC) 2, and none in B12a, B12d, B14a and B14c. Rebuilt from the VCF, each of
    the 163 on HGDP + 1000 Genomes holds the row's target; HPRC's 2 (HG03669 on chr15,
    HG02015 on chrY) hold MNVs inside the target, which no store CRISPRme reads holds (Changed, the
    known limits: an MNV beside an indel). Most of the haplotypes kept change no row: the tables of
    B1, B3, B5, B6, B8, B12a, B12d, B13a, B14a, B14c, E2 and E5 are the same as before (B8's as
    a640d92's, which differ from gate B's in `hg38_mega`'s rows by the PUTATIVE fix above; E2's and
    E5's but for two annotation columns, which gate E read from another install's files). In
    B10, 13 alternative alignments of VEGFA site 3 and EMX1 list 5 more carriers (HGDP01087,
    LP6005441-DNA_B08, LP6005441-DNA_C01; HG03779 and HG03861 on one EMX1 alignment), the integrated
    row chr10:128,732,537 (−) lists HGDP01087 too (one more target in VEGFA site 3's per-sample
    summaries), and at chr16:87,938,642 and 87,938,646 (−) HG03785's SNP rows, which name 87,938,651
    T>C and which the change keeps, become the integrated rows, where its rows naming that SNP with
    87,938,657 GACTC>G were, now among the alternative alignments; no carrier leaves any row. The
    real-data checker's SNP-row report, with its model of this change, finds the 5 carriers missing
    from those rows on gate B's B10, which list other carriers (30 lines); it cannot see a row the
    rule removed whole. Population-level searches do not read the store and are unchanged.
  - Covered by `test_snp_row_indel_carriers` (`AVariantPastTheStretch`; `ObservedPath` and
    `DictionaryPath`, end to end) and `test_check_indel_rows` (`SnpRowsReport`): 6 of the 7 new
    tests fail on the code before, the 7th a control.
- **A search on a host whose coreutils are uutils' writes its results tables right.** The search
  joined its three lists of each site's best alignment (by CFD, by fewest mismatches and bulges, by
  CRISPR-Bulge) line by line into `*.bestMerge.txt` and `*.altMerge.txt` with `pr -m -t -J`
  (`submit_job_automated_new_multiple_vcfs.sh`, as up to 2.8.1). The `pr` of uutils (rust-coreutils
  0.10.0), the default coreutils of Ubuntu 26.04 and of GitHub's ubuntu-latest from November 2026,
  joins the lines with no tab between two lists and pads the table with blank lines. A Bioconda or
  source install on such a host stopped its searches at "Integrating results", where BEDOPS'
  sort-bed reads the table (`Row begins with a tab or space`), with no integrated results, database
  or report, though the summaries and the plots made before that stage, of the three lists and not
  of the table, were right: the per-sample chr22 search below, with this release's code before the
  change, wrote 3,278 rows of 70 columns where a row has 72, then 84 blank lines, and the same
  summaries and plots, byte for byte, as the release image (docs/TROUBLESHOOTING.md section 17). The
  release image runs Debian's GNU coreutils and was not affected. The lists are joined with `paste`
  now. On 29 cases (rows with tabs, empty lists, lists of unequal lengths, lines of 1 and 8 MiB, no
  final newline, empty lines, 10,000 rows) `paste` gives the same bytes with GNU coreutils 8.32 and
  9.7 and with uutils 0.10.0, and GNU `pr`'s on all but two, where GNU `pr` changed the row itself:
  a run of two spaces or more that crosses a tab stop, which it turned into tabs (a column more),
  and a form feed, which it took for a new page (the rest of that list held back to the next page,
  up to 66 rows later, and the table longer). On real data, the per-sample and the population-level
  chr22 searches of HPRC (the README guide, NRR, 4 mismatches + 1 DNA + 1 RNA bulge, CFD only) wrote
  the same bytes before and after the change in the release image (the joined tables of 3,279 and
  3,405 lines, the integrated results, the alternative alignments, the database, the summaries and
  the plots), and the same bytes again from `environment.yml`'s environment on Ubuntu 26.04, with
  its uutils coreutils and with conda-forge's GNU coreutils 9.12 (here and in the release image, the
  logs, the run's own paths, the creation times of the PDF plots, and the report's times and SVG ids
  aside). The two sorts of the search that ran in the user's locale, `cluster.dict.py`'s of the
  indel targets and `process_summaries.py`'s of the summary by guide, run with `LC_ALL=C`, as every
  other sort of its rows does: under en_US.UTF-8 the rows of an indel cluster that tie on its keys
  came in another order, which the sort by total keeps. And `environment.yml` and the Bioconda
  recipe install conda-forge's GNU coreutils, so a search or a build run with the environment
  activated runs those, whatever the host's are (README §1.1.2). Covered by `test_merged_lists_join`
  (the search's own join lines, on the host's `paste`, and the stage of the summaries and the plots,
  which reads the three lists), which the `unit-tests` job runs, with all its other steps, on
  ubuntu-24.04 (GNU coreutils) and on ubuntu-26.04 (uutils); `test_reference_rows_once` and
  `test_merge_sites_only_rows` join their lists with those lines (they ran `pr` themselves:
  `test_reference_rows_once` failed on ubuntu-26.04 in pull request #110's run 43614988938, which
  stopped before `test_merge_sites_only_rows`, and that one failed the same way when run on Ubuntu
  26.04). `test_index_resolution`'s owner whose name holds a parenthesis is a link to Python now,
  not to `sleep`: uutils' coreutils are one program, which refuses to run under a name that is not a
  tool's, so the owner was gone at once on ubuntu-26.04. And web-e2e's in-image step installs zsh in
  its container before its tests, as the release gate's step 1 does: the zsh halves of
  `test_index_resolution`'s paths that hold a quote skipped there, which failed the step (run
  43614988845).
- **A command a search prints runs as printed where a path holds a quote.** The commands a
  search's refusal gives, to remove an INDELS index and build or download it again
  (`pool_search_indels.py`), to remove a part of a dataset `build-index-only` left unfinished
  (`unfinished_marks.py`), to clear a build lock or to name an index for its guide or its side
  (the search script), wrote each path in quotes by hand, `'<path>'`: in a working directory such
  as `Luca's data` the quote in the path ended it, and the command, pasted, waited for a quote or
  ran on other paths. Each path is now quoted as a shell reads it back (the quote in it written
  `'\''`), the same text as before for any other path, and each command runs as printed in bash and
  in zsh. Covered by `test_indel_empty_chromosome`, `test_index_resolution` and
  `test_index_format2` (IR2A-R2-4 of 2.10.0's integration review; `build-index-only`'s own
  messages are unchanged in this release).
- **On a classic install a missing allele carries nothing** (`new_simple_analysis.py`, the
  per-sample dictionary path; since 2.8.1 at least). An
  index built without `--samplesID` (the classic per-sample dictionaries, no Tier-1 store) is read
  by the dictionary path, which put a SNP carrier on each haplotype slot whose allele was not `0`:
  a `.|1` carrier was read as holding the ALT on its missing slot too, and listed on that slot's
  target, which none of its haplotypes holds (METHODS section 4: a missing call carries nothing,
  as the Tier-1 path reads it). Through the real CLI, a synthetic world B9 (a split C>A with S01
  `.|1` and S02 `1|.`, beside an SNV on the slot that holds the A) listed both on the row of the A
  alone as well as on the perfect row, and a world B3's S05 (`.|3` of C>T,G,A) likewise; a Tier-1
  install listed neither. A `.` now carries nothing on that path too (an unphased call is read as
  before, on either slot): on the classic installs of B9 and B3 those listings go, three row
  blocks of the alternative alignments each (B9's row of the A alone with them, its site's
  `Other_motifs` 150 to 149), and nothing else changes; on their Tier-1 installs, and
  population-level, nothing changes. Real data, the README guide, NRG, 4 + 1 + 1, per sample: on a
  classic install of HPRC chr22, whose VCF holds 505,187 calls of a carrier with a missing allele
  beside an ALT (417,026 in its dictionary), 28 rows of the integrated results and 295 of the
  alternative alignments list a carrier whose call has a `.` beside an ALT at a variant the row
  names (447 and 1,062 such listings), and nothing changes either: the 1,172 rows of the
  integrated results and the 5,085 of the alternative alignments are byte for byte the same
  (where a carrier's slot is missing at every variant of the target, as in an assembly's gap,
  both readings list it on the same rows); on HGDP + 1000
  Genomes chr22, which holds none (no listed carrier of its dictionary has a `.`), nothing
  changes, the 1,583 rows of the integrated results and the 3,784 of the alternative alignments
  byte for byte the same. On the Tier-1 install of each, the search is byte for byte the same (its
  logs, report and PDFs apart, for the run's name and times). `test_site_alleles`
  (`AMissingAlleleCarriesNothing`: B9, and B3's `.|3` in a dictionary of raw numbers and in
  CRISPRitz 2.10.0's split form, on the dictionary and on the tiers), failing on the dictionary
  with the code before.
- **The HGDP + 1000 Genomes and HPRC build recipes stop at a step that fails**
  (`seq_script/merge_panels/hgdp1kgp_build.sh`, `hprc_build.sh`, which the rebuild of 2.10.0's
  index set calls). They printed `BUILD_EXIT` and went on: after a failed `build-index-only` the
  HGDP + 1000 Genomes recipe exited 0 wherever an earlier index of the panel was in place (its
  last command lists them), so the rebuild's script, which stops at the first command that fails,
  went on for hours, published the reference indexes and the panel's first index, and stopped
  only at the missing index's `publish-index`. The steps before were silent too: a chromosome's
  VCF pipeline (`bcftools view`/`norm` ... `sort`, then `tabix`) ran without `pipefail`, so it
  took the status of its last stage, and a VCF cut short by a stage that failed got its `.tbi`,
  was built on, and was skipped by a run again; a chromosome of the genome folder whose source
  (re-phased BCF, HPRC VCF) was missing was skipped; and a samples file of no sample, when the
  samples of the source could not be read, was built on. Each step now stops the recipe with a
  non-zero status (the build's own exit status for a failed build), and a VCF that fails leaves
  no `.tbi`, so a run again redoes it. A chromosome the genome folder does not hold is still not
  built, and no stage reads its source now: on a test genome of a few chromosomes beside the
  real source folders, which hold every chromosome's, the recipes ran each other chromosome's
  pipeline against a FASTA that is not there, which failed, and the recipe went on. A build that
  succeeds writes what it wrote before (on chr22 with the release image: the same VCF records,
  samples files and index). Covered by `PostProcess/test_panel_recipes.py` (the recipes on stubs:
  13 of its 15 tests fail on the recipes before this fix, with 2.10.0's index names; the other
  two, each recipe's build that succeeds, pass there too).
- **An index folder that holds a macOS AppleDouble file is read by its own trees.** macOS `tar` and
  `cp` leave an AppleDouble file `._<name>` beside each file they copy onto a volume without
  extended attributes. Every reader of an index took `._NGG_chr22_1.bin`, which opens with no
  magic, for one of its trees, of index format 1 and built for a 512-nt guide (its second int32).
  So CRISPRme 2.8.1's `build-index-only` kept in place an index built for too short a guide:
  over the NGG_3 index of hg38 chr22 built for 20-nt guides, with a 21-nt PAM file at 2 DNA + 1 RNA
  bulges, it said `Reference index already present` (exit 0) with such files beside the trees, and
  stopped without them (`... is already there, built for a 20-nt guide ...`); complete-search's
  scan and the web took such an index as fitting any guide, and the search script did too where
  the file system listed such a file before the trees. With index format 2 read, more went wrong:
  a search of an index of format 2 beside such files stopped, saying it was put together from two
  builds and to remove it (`ERROR: index 'NGG_3_hg22' (...) holds trees of index formats 1 and 2,
  which no build writes together: it was put together from two builds: ... Remove it (rm -rf
  '...') and run this search again ...`), under CRISPRitz 2.9.1 too, in place of the ERROR that
  names its format; `build-index-only` and `publish-index` refused it the same way;
  `build-index-only` recorded nothing of it, and of an index of format 1 it recorded the PAM `.` of
  a 512-nt guide; and the `--prune-pam` note of a wide flank of format 2 was that of format 1. Every
  reader now takes the index's trees alone, a `.bin` that is no dot file: the search script's
  probes, `index_fit`, the coverage check and the check of a build. The reference and variant
  searches hand the engine a view of those trees alone where such a file is there: CRISPRitz
  2.10.0's `searchTST` stops on a folder that holds one (`ERROR: the .bin files in '...' are named
  for more than one PAM ('.', 'NGG'): ... remove the others.`). `publish-index` leaves `._<name>`
  files out of the archive, and has the `tar` of macOS add none of its own. With a development
  build of CRISPRitz 2.10.0, on hg38 chr22 (`build-index-only` of NGG at 2 + 2 bulges, then
  `complete-search` of `ACTGAAATCTGTAAGCAGGC` at 4 mismatches + 1 DNA + 1 RNA bulge), with a `._`
  file beside each file of the index (its two trees, `.pam_build` and `.index_meta.json`): of an
  index of format 2, the 779 rows of the index without them, byte for byte, where the search
  stopped as above; the same of an index of those two trees alone, with no record beside them, which
  the engine, handed the folder as it is, refuses; of an index of format 1, those 779 rows and the
  note of format 1; and under CRISPRitz 2.9.1, the ERROR that names the format of the index of
  format 2, and the 779 rows of the one of format 1, as CRISPRme 2.8.1 gives them. With the 21-nt
  PAM file, `build-index-only` stops on either index as above (on 2.9.1, before: `Reference index
  already present`); over either index found in place without its record, it records what it
  holds (its format, NGG, the 3′ side, a 20-nt guide); the archive `publish-index` makes of the
  index with the image's `tar` and `pigz` holds no `._` file (before: four); and a `--prune-pam`
  NGG search off an 8-nt flank of format 2 so copied gives its row and no note. Each search and
  build that does not stop ends with exit 0 and nothing on stderr. The INDELS search hands each
  chromosome's sub-index to the engine as it is, as 2.8.1 does: CRISPRitz 2.10.0 stops on one that
  holds such a file, with the ERROR above.

- **A VCF line that lists several ALTs is read one ALT at a time, each carrier's genotype against
  that ALT's own allele index where its genotypes tell it.** Such a line keeps its raw genotype
  (`1|2`) under every ALT its sample carries, and the readers took "1" for "this ALT": the Tier-0
  registry counted the second ALT's copies as reference (on chr22 of HGDP + 1000 Genomes with its
  split records joined into such lines, 42,952 of its 43,389 positions of several SNP ALTs had an
  ALT with a wrong global AC: chr22:10,570,455 T, AC 2 in the registry against 2,977 of 8,182 in the
  VCF, and Variant_MAF was wrong on 3 to 10 rows per guide); the observed path guessed an ALT's
  index from its own carriers' most frequent token (`_alt_index_for_record`, wrong for 449 of 45,837
  ALTs, 2 or 3 carriers lost per search); and the dictionary path put a `1|2` sample's first ALT on
  both its slots. The allele index of an ALT is now the token all its carriers share, narrowed by
  what the position's other ALTs of a line of several ALTs need (every ALT of one character the
  dictionary lists there, the `*` of a spanning deletion among them, in every reader: the indel
  path's reader of an install without a Tier-1 store dropped the `*` first, so a `1|2` carrier of
  `G>T,*` whose `*` another sample carries alone was read without phase there and with T on its
  first slot through the Tier-1 store). An ALT whose carriers hold no index but 0 and 1 settles
  none: CRISPRitz 2.10.0 lists every line of a position, and the `1` of a line of one ALT, or of the
  entry it merges from two lines (written as one of a line of one ALT), numbers that line, not the
  others: read with it, `C>G` (S05 `1|0`) beside `C>A,CT` (S06 `1|2`: A on its first slot, the
  insertion on its second) would tie A to `2`, the insertion's number, and list S06, which holds A
  beside the deletion `TC>T` on its first slot, a CFD-1.0 target 2.8.1 reported, only for the
  deletion's 1-mismatch target (CFD 0.455). Within one line of several ALTs no such ALT settles an
  index another needs (a carrier of two one-base ALTs is listed under both, with both indexes), so
  the narrowing loses nothing there. Where the genotypes cannot tell (every carrier of two ALTs is
  `1|2`, or of an SNV and an indel or a `*` of its line, which no dictionary entry holds, beside a
  line of one ALT of the position too), the carrier holds one copy on an unknown slot and is
  resolved without phase (PUTATIVE): S06 is listed, PUTATIVE, for its CFD-1.0 target, and synthetic
  worlds of such lines pass the real-data check in both modes. CRISPRitz 2.10.0 writes each ALT of
  such a line in split form in the dictionary (a `1|2` carrier of `C>A,T` reads `1|0` under A and
  `0|1` under T), which ties every one, two lines of several ALTs at one position included; the
  narrowing above reads a dictionary of CRISPRitz 2.9.1, on which two lines of several ALTs at one
  position are not told apart (an ALT of one can be tied to an index of the other's: the pre-flight
  check of every run warns of such positions among each VCF's first 1,000 records, the full input
  validation of every one, and the real-data check refuses such a run). No published panel holds one
  on chr22 (HGDP + 1000 Genomes, HPRC and mega: 0 lines of several ALTs, 0 `*`), and the 33,993
  lines of several ALTs of HF's raw HPRC `vcfwave` chr22 VCF are each alone at their position. The
  real-data check verifies the positions a dictionary in split form holds (Added). The population
  summary of a phased panel decides a carrier the genotypes cannot tie without phase too (it read
  the unknown slot as slot 0, a cis copy of the row of each ALT of the line). The Tier-1 store holds
  each ALT's genotypes read so (`1|0` and `0|1` for a `1|2`), and a store of an earlier release is
  read the same way. The sites-only (mega) registry builder and its indel AF companion read such a
  line one ALT at a time, each with its own AF and, where the ID column lists one per ALT, its own
  ID; they skipped it whole (the dictionary gives each ALT the line's first ID: see the known limit
  under Changed). A position of split or biallelic records reads as before. These lines come from
  HF's raw HPRC `vcfwave` VCFs (33,993 on chr22), the 2019 HGDP data `complete-test` uses, and
  `gnomAD-converter --multiallelic`. Covered by `PostProcess/test_site_alleles.py`,
  `PostProcess/test_build_mega_registry.py` and the SNP+indel oracle, which now fails a per-sample
  SNP row naming two ALTs of one position: the per-sample run of the code before this change lists
  its site N2's lone `2|1` carrier of an ALT on a line of several ALTs on 3 such row blocks, which
  the oracle counted and did not check; this release's lists none.
- **A haplotype slot holding two ALTs of one position is no haplotype: the sample is PUTATIVE
  there, a carrier of each ALT's row, and no row names two ALTs of one position.**
  With every ALT of a split site in the dictionary, a panel's split records phased one by one put
  two ALTs on one slot (672 sample-positions on chr22 of HGDP + 1000 Genomes): the per-sample
  analysis made it one CONFIRMED haplotype holding both, a row naming two alleles at one position
  (chr22:10,661,629 G and T for NA18869, CONFIRMED in 190 alignments), and listed the sample under
  neither ALT's row. The PUTATIVE branch now takes at most one ALT of a position in each
  combination, the union above `CRISPRME_IUPAC_CAP` variants included: one union per choice of ALT,
  at most 16 a sample, and past that one, holding at each such position the ALT nearest the guide
  (uncapped, NA19042, PUTATIVE in the IGL window chr22:22,881,180-22,881,205 and carrying two or
  three ALTs at 16 of its 26 positions, gave 8.5 million unions there, and 90 GB; now 331 distinct
  haplotypes in all for the window's 790 carriers, in 0.1 s). Through the real CLI, on an index
  CRISPRitz 2.10.0 built from the 10,429 HGDP + 1000 Genomes records of chr22:22,860,001-22,899,000,
  a per-sample search of TGGGGGATAAATATGCTTGC (NGG, 2 mismatches; its protospacer is
  chr22:22,881,187-22,881,206) now takes 58 s in all, its largest process at 0.55 GB; before, its
  SNP post-analysis was stopped after 40 minutes, at 15 GB, having treated 76 of the 384 alignments
  that hold more than 10 variants. The population summary decides such a carrier without phase, as
  it now decides a carrier whose genotype at a variant of the row is unphased; the SNP+SNP
  co-occurrence companion counts positions, not variants, so two ALTs of one position are no
  co-occurrence; and a sites-only dataset's co-located union takes one ALT of a position (one union
  per choice, at most 16 a window). The phase label is per row, so a row such a sample shares reads
  PUTATIVE for all its carriers. An indel row resolves a carrier whose indel's slot holds two ALTs
  of a position PUTATIVE too, among those ALTs: its ALT copies there fill its slots, so the
  reference is no option (METHODS section 4). Covered by `PostProcess/test_observed_haplotypes.py`,
  `PostProcess/test_site_alleles.py` and `PostProcess/test_indel_haplotype_resolution.py`.
- **The dictionary path keeps only the ALTs a target's own column holds, as the observed path does
  (#139); a sites-only dataset substitutes every ALT its registry lists, as up to 2.8.1.** The
  dictionary path, and a genotyped panel's registry read alone (`download --no-genotypes`),
  substituted every ALT listed at a position, an ALT the code the engine matched does not hold
  included, so the two paths could report different rows for one window: those sources list what the
  enrichment coded, so such an ALT is another position's. A sites-only (mega) registry built before
  this release is read from its VCF, every record of it (the rebuilt mega's reads the records as the
  enricher does: Changed, below), and lists ALTs the enrichment never coded: on an index built by
  CRISPRitz 2.9.1 or earlier, as every mega index published until the rebuild, the earlier records
  of a split site (the enrichment codes the last PASS record's), and on any index non-PASS records.
  Each is the panel's own allele at its own position, so a sites-only dataset substitutes every one
  at a variant column, whatever its code, a Q included, as 2.8.1 did. Applied there, the dictionary
  path's filter lowered the highest CFD of 114 sites in a search of the published
  `NRG_3_hg38+hg38_mega` (chr22; the README's guide, ACTGA, TRAC, EMX1 and VEGFA site 3; NRG, 4
  mismatches + 1 DNA + 1 RNA bulge, population-level; against 2.8.1): 110 for a PASS ALT the 2.9.1
  code left out (chr22:10,752,820 C>A, whose later record C>T is the coded one) and 4 for a non-PASS
  one, 22 of them from 0.1 or more and 2 from 0.5 or more (VEGFA site 3's chr22:22,893,912 from
  0.585 to 0.327, TRAC's chr22:22,900,049 from 0.524 to 0.127); this change alone gives 2.8.1's
  20,338 sites with 2.8.1's highest CFD at every one, and no row naming two ALTs of one position
  (2.8.1: 4 of the integrated table's), with nothing on stderr (CRISPRitz 2.9.1, the 2.8.1 image).
  With this release's indel fixes, which place a row that starts on a base an insertion adds at its
  anchor and compare an indel row at its cluster position on its haplotype, where a population-level
  search writes one row a site (entries below), the search gives 20,093 rows there with the
  sites-only density guard and 20,099 without it (of the 810 and 803 rows of 2.8.1 it no longer
  writes, 780 and 779 name an insertion), none naming two ALTs of one position, with nothing on
  stderr (CRISPRitz 2.10.0). A target that only such an ALT brings within the search's budget is
  still not found on that index: the mega index rebuilt by CRISPRitz 2.10.0 codes every PASS ALT
  (METHODS section 2). Covered by `PostProcess/test_site_alleles.py`.
- **On a row of several variants, the rsID and AF lists follow its variants: one rsID and one AF a
  variant, in the order of `Variant_info_genome`, and two variants of one frequency give it each.**
  The merge of a cluster's rows (`remove_contiguous_samples.py`) sorted the variant, rsID and AF
  lists each on its own, as text, and kept each value once (the known limit 2.8.1 stated: on ACTGA,
  953 of 1,967 rows of two or more SNPs out of order). It now keeps (variant, rsID, AF) together; a
  variant two datasets of a search give with two rsIDs or AFs lists both pairs, one after the other,
  and an rsID field holding two IDs (a VCF ID `rs1;rs2`, which the dictionary holds as `rs1,rs2`)
  reads `rs1;rs2`, one item. The report's MAF, the lowest AF of the row, is unchanged. Covered by
  `PostProcess/test_site_alleles.py`, `PostProcess/test_generate_report.py` and
  `PostProcess/test_representative_tiebreak.py`.

- **A per-sample SNP row no longer lists a carrier whose haplotype holding its SNPs also holds
  an indel that changes the target** (every release with per-sample genotypes; the known limit
  2.8.1 stated).
  - The enriched genome holds SNPs only, so a SNP row's carriers came from SNP genotypes alone,
    and an individual was listed whose own sequence there is the indel's (on the indel row, when
    in budget). On chr22 of the HGDP + 1000 Genomes panel an alternative alignment at
    chr22:21052638 − listed the 1,292 carriers of 21052641 G>A, which sits on the same 1,448
    haplotypes as 21052640 T>TCACC: none of them has that target.
  - Such a carrier now leaves the row, read on the phased indel genotype store the indel
    post-analysis reads, on the dict-less tiers and on the classic dictionaries alike, by the
    rule 2.8.1 applies to an indel row's second indel. An indel
    changes the target when it deletes or replaces a base of its span (protospacer and PAM) or
    inserts bases between two of them; not when its deleted bases all lie outside the span (its
    junction at or past the target's edge), nor when it inserts before the first base or after
    the last. Whether the bases change is read on the haplotype's own bases: a repeat unit gained
    or lost at the target's edge leaves them, and the carrier stays. A phased carrier is decided
    by its haplotype (an indel on the other haplotype takes nothing off); one homozygous for an
    indel that changes the bases leaves the row; one whose indel call is unphased cannot be tied
    to a haplotype and stays, PUTATIVE. An indel at the position of a SNP the row names is
    another allele of that base, a phasing artefact, and takes no carrier off; one whose REF
    holds the base of a SNP the row names at another position puts two records of that base on
    the carrier's slot, whose bases then cannot be read, and the carrier leaves the row, as the
    carrier gate reads such a slot (Added): on the genome-wide search below, 89 listings are of
    this kind, among them the whole row chr5:4507931 (+), whose 57 carriers all hold
    chr5:4507932 CTTTCA>C on its slot; on chr22, TRAC's 46177780 (−) no longer lists HG02652,
    HG02653 and HG04056, whose slot of its 46177786 G>C and 46177787 C>T holds 46177784 AGGC>A.
    A haploid call --
    a male's on chrX outside PAR -- is his one haplotype's (see the next entry), so an indel of
    his that changes the target takes him off the row, whatever else that haplotype holds. A
    row left with no carrier is not reported. Population-level searches are unchanged (their
    rows are worst-case composites), and so is a search with `CRISPRME_INDEL_SNP=0`, the opt-out
    of the SNP+indel co-occurrence: it does not read the store, and its SNP rows list their
    carriers as 2.8.1's do.
  - README guide, HGDP + 1000 Genomes, NRG, 4 mismatches + 1 + 1, per-sample (2.8.1 output,
    checked against haplotypes rebuilt from the phased VCF): genome-wide, 280 of 65,184
    highest-CFD SNP rows of the integrated results listed such carriers (28,700 listings,
    13,525 of them carriers homozygous for the indel), and 208 had no other carrier (none at
    CFD ≥ 0.2, highest 0.112); 210 of 39,752 alternative alignments (24,145 listings), 152 with
    no other carrier. TRAC guide: 157 of 49,841 rows (30,340 listings), 97 with no other carrier
    (highest CFD 0.049). chr22 alone: 3 rows and 7 alternative alignments. After the fix,
    checked the same way genome-wide: none, but for 2 listings whose indel sits at the position
    of the row's SNP (a phasing artefact, kept as at an indel row's own position).
  - The same search on chr22, released 2.8.1 image against 2.10.0's post-analysis on it (CRISPRitz
    2.9.1, index format 1), per-sample: 1,574 → 1,570 integrated rows and 3,756 → 3,753 alternative
    alignments (without this fix, 1,573 and 3,757). This fix takes off the rows at 26806221 (−),
    27144006 (+) and 30569221 (−), and the alternative alignments at 21052638 (−), 27795808 (−),
    42848613 (−) and 44756100 (+), whose `Other_motifs` go down by one; none of their listed
    carriers has the target. At 21052638 it is 2, as in 2.8.1, not the 3 it is without this fix:
    21052639 (the row 2.8.1 placed at 21052642, now at its insertion's anchor) takes the place of
    the SNP-only alignment of 21052641 G>A. One row (24441929 (+)) and 3 alternative alignments list
    fewer carriers. The summaries by guide and by sample, `observed_haplotypes_raw`,
    `observed_haplotypes.tsv` and `phase_confirmation` follow; the dense-window BED and the
    co-occurrence companions are unchanged. NRR, per-sample: 3,987 → 3,982 integrated rows and
    11,581 → 11,577 alternative alignments (without this fix, 3,985 and 11,583): the same rows and
    alignments go, and two more alternative alignments, 27795809 (−), another alignment of
    27795808's SNP, and 47366716 (−), the highest-CRISPR-Bulge alignment of its site's row, whose
    block now shows the site's reference alignment; 5 alignments list fewer carriers (27782673 (+):
    1 of 17). TRAC guide, per-sample: 2,803 → 2,796 and 7,508 → 7,504 (without this fix, 2,800 and
    7,509): the rows at 22629803 (+), 23029103 (−), 29864083 (−) and 42909550 (−) and 5 alternative
    alignments go (CFD at most 0.031), 3 alignments list fewer carriers, and so do the SNP+SNP
    co-occurrence companion's 6 lines of 46177780 (−) (729 → 726 carriers; its `MinAF_bound` is the
    pair's marginal bound and does not change). Population-level searches give the same tables with
    and without this fix (2,198 → 2,197 rows, by the merge's change under Changed). Where rows go,
    the CRISPR-Bulge score of another alignment scored in the same batch can move in its last
    printed digits (NRR 38558318 (−): 3.56555e-16 → 3.56556e-16; 3 alignments in these searches);
    that changes no block's choice of alignment (the one block that changes, NRR 47366716 (−) above,
    changes because its alignment went).
  - Cost (per-sample searches only): the SNP post-analysis reads the indels of the store near
    each chromosome's SNP targets (839,234 of its 17.2 million genome-wide, 3 to 46 s a
    chromosome, in parallel) and reads a carrier's bases only where it holds one that changes a
    target, once per case. Genome-wide, side by side on one host, the SNP post-analysis took
    14 min 21 s against 13 min 42 s without this fix (+5%), less than the spread between runs
    on that host (9 min 11 s with this fix and 9 min 32 s for 2.8.1 at other times); its
    largest worker 2.03 GB (1.83 GB; a median of +0.1 GB a chromosome); chr22: 43 s (37 to
    38 s).
  - Covered by `PostProcess/test_snp_row_indel_carriers.py` and the SNP+indel oracle, which now
    checks every per-sample SNP row's carriers against their haplotypes and plants sites Y1-Y4
    (cis, trans, homozygous, unphased, a G run at the target's edge, an always-cis SNP). Without
    this fix that check fails 62 times (57 row blocks at 11 sites, and the Y sites'
    expectations) and 6 in the Cas12a profile (the SNP-only rows of C3 and C5), on top of the
    indel-row checks above: the released v2.8.1 image fails the two 166 and 53 times (the whole
    oracle, with the check the merge fix below adds, 168 and 53).
- **A per-sample row on chrX no longer names a male whose one haplotype holds an allele inside
  the target that the row does not.** On the dict-less tiers a male's calls on chrX outside PAR,
  which are haploid, were read as an unphased sample's: every subset of his alleles in a window
  was a haplotype he could have, so a row could list him for an alignment that holds some of them,
  though his one haplotype holds them all and its sequence there is another. His calls in a
  window are now that one haplotype, as the classic dictionaries read them already, and he is
  listed for the alignment it has, or for none. On the genome-wide per-sample search of the
  README guide (HGDP + 1000 Genomes, NRG, 4 + 1 + 1), 23 chrX rows whose listed carriers were all
  such males, none of them with an indel that changes the target, are gone (at chrX:144234310(-)
  all 171 also hold chrX:144234328 T, at chrX:19417344(+) all 85 chrX:19417355 A), 5 keep their
  place with another alignment and 13 list 1,460 carriers fewer: in all 1,924 carrier listings
  leave 51 SNP alignments of the rows' three blocks (this release's search of chrX with and
  without the fix). With this release's other fixes, the search returns 170,455 rows against
  2.8.1's 170,660 (chrX 8,221 against 8,249). Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_haplotype_prioritizer.py`.
- **A `--per-sample` search of an index without the dict-less tiers no longer reports a dense
  window by its greedy worst-case alignment.** On the classic dictionaries a window denser than
  `CRISPRME_IUPAC_CAP` was reported by an alignment that took every allele matching the guide and
  listed the carriers of any of them, so that nobody need carry it: on the self-test's
  `NGG_2_hg38_chr22+hg38_1000G` the README guide (`20bp-NGG-SpCas9`, 4 mismatches + 1 DNA + 1 RNA
  bulge) gave 5 such rows (chr22:22410074, 22687072, 22687116, 22698190 and 22888934), naming 102
  individuals as carriers 114 times. Such a window now gives the haplotypes its carriers have, read
  from the dictionaries as from the tiers: the same search returns 560 rows against 565, the five
  gone. Two rows that started on a base an insertion adds start at its anchor (chr22:17434485 (+)
  and 21052639 (−), which 2.8.1 placed at 17434488 and 21052642: an entry below), and nine others
  differ: chr22:44864861 lists one carrier fewer and chr22:42848613 one other motif fewer (an
  indel in the target, two entries above: every one of the 87 haplotypes that carry the SNP of
  the alignment gone, chr22:42848616 A>T, carries the insertion at chr22:42848614 too),
  chr22:50763084's CRISPR-Bulge score its last digit (3.61989e-21, 3.6199e-21: a score of another
  batch), and six the order of their rsID and AF lists alone (an entry above). Neither
  `complete-search` nor the report says any longer that a dense window can be such an alignment
  (but the report of a 2.8.1 search's results, read again), and neither does a per-sample row's
  `High_variant_density_region` note (the next entry). The report tells a search of this release by
  the carrier gate's sidecar, `.carrier_gate.json`, which the search now writes when the gate
  fails too (status `failed`: the inputs card's **Carrier gate** row says the gate failed and the
  rows are shown unchecked), and, where there is none, by the version `complete-search` records in
  the run's `.version.txt`; before, a failed gate's search removed it, and the report of such a
  run said that a dense window could be a greedy alignment. (A copy of a result folder by a glob,
  which skips dot files, loses these with the run's mode and datasets, `.search_mode` and
  `.untiered_datasets`, and the report reads it as a population-level search, which no such text
  concerns: copy the folder whole.) Covered by `PostProcess/test_haplotype_prioritizer.py`,
  `PostProcess/test_phased_haplotype.py` and `PostProcess/test_generate_report.py`.

- **A per-sample row is no longer noted as a dense window's greedy worst-case alignment, and the
  report says how the search reported its dense windows.** A per-sample search has reported a
  genotyped dataset's dense window by the haplotypes its carriers have, and by its reference
  row, never by a greedy representative, on the dict-less tiers since 2.7.10 and on the classic
  dictionaries since this release (the entry above), yet in either mode
  `High_variant_density_region` said of each of its rows, after the window's variant count,
  that "a greedy worst-case alignment is reported here; additional haplotype alignments may
  exist", the report's legend that "such dense windows are reported greedily (one
  representative alignment is shown)", and the `--report-full` note that "a single greedy
  worst-case alignment is reported for each". A per-sample row now gives the window's variants,
  sequences and IUPAC protospacer, and says `the haplotypes its carriers have are reported here`
  (the carrier gate's wording, under Changed), as the BED's new `greedy` column says, and so do
  the report's legend and its note on the dense windows near the top-ranked sites. It says
  greedy where that column, or the row, says a greedy worst case stands for the window: a
  population-level row, or a sites-only dataset's, which names no carrier and is the
  population-level analysis's in either mode (the report says so of it where such a row is
  flagged); a BED of 2.8.1, which has no such column, keeps 2.8.1's note. The report reads such
  a row as before: it takes a dense window's row for its greedy alignment only when no dataset of
  the search has the tiers, in the results of a search before this release, and doubts a worst
  case in a hyperdense window (under Added) only where one stands for a dense window. On chr22 of
  the HGDP + 1000 Genomes panel (five guides, NRG, 4 + 1 + 1, per sample) 50 rows carry the note,
  as many as with 2.8.1; on the published index, the README guide's per-sample search has 2.
  Covered by `PostProcess/test_generate_report.py`.

- **A search with no bulges no longer builds an index.** It scans the genome's FASTA files, and a
  variant search the enriched genome's when it is here whole, so it opens no index; it built the
  reference index `<PAM>_1_<genome>` all the same (hours on hg38), and a variant one, which nothing
  read, and under `--index-path` it stopped on a library that held no reference index. Its INDELS
  index, which the indel search reads at any bulges, is still found or built as before. The web's
  progress page still reads the indexing step as done. A personal-assembly search with no bulges
  no longer builds a reference index per haplotype. On chr22 with HGDP + 1000 Genomes, a
  search with no bulges of `NGCG`, which no installed index holds, built only the index of its
  indels, `20-NGCG_1_hg38+hg38_HGDP1kGP_INDELS`, in 50 s with nothing on stderr, where 2.8.1 built
  `NGCG_1_hg38` and `NGCG_1_hg38+hg38_HGDP1kGP` as well (54 s); its record of the indexes searched
  says `Reference_index none` and `Variant_index:hg38_HGDP1kGP none`, each with why, the second
  naming that index of its indels. The record says `none` for the variant index of such a search
  wherever its enriched genome is whole, an installed index of the search's PAM beside it or not:
  it named that index, with its bulges, as the index searched, and the report's summary with it,
  though only the genome was scanned (every local or Settings build keeps its enriched genome, so
  a web search with no bulges, "Max edits" at 0 bulges, is the common case). On chr22 with HGDP +
  1000 Genomes, the `NRR` indexes installed and the enriched genome in place, a search with no
  bulges of `NRR`, and one of `NGG` which only those indexes serve, each record
  `Variant_index:hg38_HGDP1kGP none: a search with no bulges scans the variant genome; its
  indels: NRR_3_hg38+hg38_HGDP1kGP_INDELS`, and their reports' summary rows say it; each named
  `NRR_3_hg38+hg38_HGDP1kGP`, with its two bulges, before this.
- **A search its input check refuses leaves its output folder empty.** A guide without its
  PAM's `N` padding, for one, is refused before the search starts, but the run had written
  `.command_line.txt`, `.version.txt`, `Params.txt` and `guides.txt` into `Results/<output>/`,
  so the corrected command, with the same `--output`, stopped on `Output folder ... not
  empty!`.
- **Load Example selects the PAM and the genome it computed.** It picked the installed default PAM
  and then returned "20bp-NRG-SpCas9" and "hg38" whatever was installed.
- **The web form's bulge cap read an index built for the other side of the guide as serving.** Its
  mirror of the search script's choice had no side rule: it now takes an index only for a PAM on
  the side its `.pam_build` (or its name) records, as the search does.
- **`crisprme.py setup` exits non-zero when its download fails.** It caught the legacy script's
  failure, wrote `Legacy database setup exited with error code 1` with no end of line, and exited 0
  (with no network, a `requests` traceback and status 0).
- **setup's progress lines come as they are printed.** Into a pipe or a log file, the download
  script's progress lines came at its end, after its errors, so a merged log read out of order.
- **setup's test-data URLs no longer hold `//`.** The base URL ended in `/` and each URL added
  another (`.../test/data//samplesIDs/...`); GitHub answered 307 and the download worked.
- **`generate-report` says why a folder has nothing to report.** On a search that found no
  off-target, and on an assembly-search's combined folder, it ended on a `FileNotFoundError`
  traceback. It now says, in one line, that the folder holds no integrated results (and
  why), or that assembly-search writes the combined report there itself.
- **A PAM-less search records its nuclease as `NO-PAM` from the command line too.** complete-search
  took the third field of the PAM file's name, `NO`, where the web reads `NO-PAM`.
- **environment.yml installs pigz**, which the Docker image has and `publish-index` packs an index
  with on every core.
- **The one-click apps start nothing on half the data after a failed first download.** The
  Windows app's first Start ran `download --what all`, the variant index's download and the app
  with `;` between them, so a failed download went on to the next and started the app on half the
  data; each step now runs only when the one before it succeeded (`$LASTEXITCODE`: Windows
  PowerShell 5.1 has no `&&`). And both apps, the macOS one too, chose between
  setting up and opening the app by `Genomes/` alone, which the download makes in its first
  minutes, so the next Start after a failed download opened the app on part of the data. The
  setup now marks the data folder (`.setup_unfinished`) until both downloads have ended well: a
  Start after a failure sets up again, picking up what is there, and the failure says to click
  Start again to finish setting up. Checked with the macOS app's AppleScript under `osascript`
  and `install.ps1` under PowerShell 7, each with a stub `docker` that fails the index download,
  then not; an install of an earlier installer, with `Genomes/` and no mark, opens as before.
- **A search no longer edits the user's `--vcf` and `--samplesID` lists.** The search script
  appended a newline to each, for `while read`, and cut it off again at its end: a run that
  ended early (no off-target, an error, Ctrl-C) left the newline in them, and a read-only
  `--vcf` list failed the write, on stderr, which fails the stage. It reads copies in
  the output folder (`.vcf_list_searched.txt`, `.samplesID_list_searched.txt`).
- **A `--genome` folder or a working directory with a space in its path is refused up front**,
  by complete-search and by build-index-only, each in one line that names the command: the
  search script takes both paths into its commands unquoted, and failed later with a path that
  is no folder's. The working directory is checked first; for the genome folder, the
  line says to move it or to link it from the working directory under a name without one (`ln
  -s '<folder>' <working directory>/Genomes/<a name without spaces>`), which the search takes.
- **The Settings genome upload says what to do with an archive of gzipped FASTA files.** It was
  refused with `no .fa or .fasta file in X`; it now names the `.fa.gz` files it holds and says
  to gunzip them, or to upload one `.fa.gz` a sequence.
- **A PAM file whose first line is not the motif and the length, one space apart, is refused as
  INPUT_FORMATS §4 says.** complete-search checked only that the last field of the first line is a
  number: a line of the length alone made `Results/<output>` and failed the input check later, one
  with a third field (`N...NGG 3 4`) searched with that field for the PAM's length, and a blank
  first line, with the motif on the next, was refused as a file of two motif lines. Each gets the
  one-line refusal of a first line that is not `<motif> <length>`, before anything is made.
- **CRISPR-Bulge's scoring leaves nothing in the temporary folder.** TensorFlow's autograph writes
  the code it generates to a module in `$TMPDIR` and removes it at exit, but importing it left
  `__pycache__/__autograph_generated_file*.pyc` there, one a run: in the data folder itself under
  `CRISPRME_TMPDIR=/DATA`. The scorer's worker writes no bytecode
  now (`PYTHONDONTWRITEBYTECODE`, as a user's own setting is kept): a read-only container's search
  with `-e CRISPRME_TMPDIR=/DATA` leaves `/DATA` as it found it, its results those of 2.8.1.
- **A Settings Direct URL download is laid out as an upload is.** A `.fasta` file goes in as a `.fa`
  file, and the hidden files of an archive are left out: a `.fasta` file that needed nothing else
  stayed so, which no index or search reads, and the `._chr1.fa` that macOS `tar` adds beside
  `chr1.fa` went in, with which a search stops. `chr1.fa` and `chr1.fasta` in one archive are two of
  one name, refused as an upload refuses them. docs/SETTINGS_DATA_MANAGER.md said so as a limit.
- **RELEASE_CHECKLIST's HPC route runs from a clean host environment and a fresh sandbox.**
  Apptainer passes the host's environment into the container (a login shell's `CONDA_*`
  reached it on a cluster node), and steps 2-4b reused the writable sandbox step 1 had left its
  caches in.
- **The web results page no longer warns of "Multiple perfect matches" for a search of several
  guides with one perfect match each.** It counted the perfect-match sites of every guide
  together, so two guides with an on-target each got the red banner that no on-target can be
  told. It counts them per guide, as the report's banner does, and names the guide.
- **A 5′ search refused for want of an index names the PAM-less index whose flank is too wide
  for it.** A search skips, without a word, a PAM-less index whose flank is wider than a 5′ PAM
  (the engine reads a 5′ PAM off a flank of its own width only), so the refusal named none of
  the indexes there, or blamed the index's recorded side. The refusal under
  `--index-path`, the search script's refusal of a variant search, and complete-search's
  pre-flight now say, for example, that `NNNNNNNN_2_hg38 is a PAM-less index whose flank is 8
  nt, and TTTV is a 5' PAM of 4 nt`, and that the search needs `NNNN_2_hg38` or `TTTV_2_hg38`.
- **docs/DYNAMIC_PAM_INDEX_COMPAT.md says what the release does.** Its CLI, web and PAM-picker
  sections called planned what 2.10.0 now does, and described a CLI that took any PAM inside an
  index's own and passed `--prune-pam` by itself, which 2.8.1 did not; they now say
  what ships and how it differs from the design, and that a search no installed index serves
  builds an index of its PAM where it can, as before (it said every one was refused). METHODS
  §9 no longer says that one index answers one PAM, nor that a search takes no all-`N` index of
  another width without the flag.
- **validate-benchmarks' read-only smoke can fail.** It made the code folder read-only with
  `chmod -R a-w` in a container that runs as root, which writes through permission bits with
  `CAP_DAC_OVERRIDE`, so a write into the code folder passed and the step could not fail.
  Its container drops the capability (`--cap-drop DAC_OVERRIDE`) and works in a folder of its
  own; RELEASE_CHECKLIST T-38 says so. Run on `pinellolab/crisprme:v2.8.1` with this tree: a
  search script planted to write into its own folder fails the step (`Permission denied`), and
  passes it without the flag.
- **A Settings genome upload of another kind of file is refused on its first chunk, and every
  refusal of an upload is answered as the client's.** A file that is not FASTA, an NCBI
  Datasets `.zip` for one, was taken for a FASTA file and refused once whole, for its first line,
  the archive's bytes, with HTTP 500 `finalize failed: ...`, as was every refusal of what an
  upload holds. An upload whose name is not `.fa`, `.fasta`, `.fa.gz`, `.fasta.gz`,
  `.tar.gz` or `.tgz`, or whose first bytes are not what its name says (gzip, or FASTA text), is
  refused before the rest of it streams in, and a refusal at its end (an archive of gzipped FASTA
  files, a truncated gzip, a VCF upload into a registered folder) is answered 400 with its reason;
  so is a personal-assembly bundle that is no archive (`not a gzip file`). A failure of the
  server is still 500.
- **validate-test downloads the brute-force references of its own release.** They came from the
  main branch, and are md5-checked against the registry the release ships, so the day main
  regenerated one, validate-test of every installed release (Bioconda leaves the references out
  of its package) failed. They come from the release's tag (`v<version>`, which
  `crisprme.py validate-test` passes on), or from main for a version with no tag yet.
- **`PostProcess/bench_cbulge.py` does nothing on import.** It changed the working folder and the
  module path of whatever imported it, to a developer's path, or failed to import where that path
  is not; it takes the CRISPR-Bulge repository from `--repo` or `CBULGE_REPO` when run.
- **The report's "Panel: N individuals" counts the samples the search ran with.** It counted every
  list in `samplesIDs/`: the datasets not searched, and the lists Settings writes.
- **build-index-only with no `--samplesID` no longer calls the tiers in place missing.** Run as a
  search's ERROR says to run it, to rebuild an INDELS index, it left the dict-less tiers of the
  build before as they were, and said, in a loud WARNING on stderr, that the index was MISSING
  them, INCOMPLETE. It says, on stdout, that they are kept; with none in place, or
  ones a stopped run left unfinished, it warns as before.
- **The web status page says why the search was not run when an INDELS sub-index is empty or
  missing, or the genome folder is not as a search needs it.** Each got the general "remove it and
  try to submit again", though a new submission fails the same way; the banner now gives the ERROR,
  and for the genome folder what `genome_layout.py` says of it, with the command that fixes it.
- **Settings shows an index's display name.** The Installed indexes list and the Remove card named
  an index by its folder alone, never by the display name given it (`build-index-only --name`, or
  the Display name of a build there), which the search form shows: both show it beside the
  folder.
- **Six function-based test modules run under `python -m unittest`.** Each reported `Ran 0 tests`
  and `OK` there, a false pass; a `load_tests` hook collects every test function. CI
  and the release checklist still run them as scripts too.
- **Four web test modules skip their classes where Dash is not installed.** They raised SkipTest
  at import, which `python -m unittest <module>` reports as a traceback and an error.
- **With no `--bDNA`/`--bRNA`, a search under `--index-path` takes the bulges that library
  serves.** complete-search chose 1 bulge of each type when the genome's FASTA files were there
  to build a reference index from, or the working directory's library held one, though under
  `--index-path` a search reads the reference index from that library alone and builds none
  there: given a library with no index of the PAM, it then stopped on `no matching reference index
  under --index-path`. It searches with no bulges, which needs no index, and its
  WARNING says to install an index of the PAM in that library, or to run without
  `--index-path`.
- **A search leaves no hidden `.binview/` folder in its results.** The engine reads an index
  folder that holds `.bin` files alone, so a search hands it a folder of links to the trees of an
  index with a sidecar (a download's, and since 2.8.1 every index a search or `build-index-only`
  builds), which stayed in the result folder. It goes as each search ends, whether
  the search found targets or failed.
- **Submit makes no job folder for base-editing values the form does not offer.** With base
  editing on, a window bound that is no whole number, or a nucleotide that is no base, was refused
  (by `int()` and an `assert`) only after the job folder and its files were made, so each such
  request left a folder that never ran, as a Max edits value did before 2.8.1. The
  values are checked with the others, first.
- **The Personal assembly tab offers every PAM installed and the app's bulges, whatever the
  Reference tab's genome and variant dataset.** Its PAM list, its bulge options and the note
  under them followed the hidden dropdowns of the Reference tab: with a VCF dataset
  selected there that had no index, it offered 0 bulges only, with a note about that dataset's
  index, and with an NRG variant index, NRG alone, though an assembly search indexes each
  haplotype itself; its Submit took the same counts. It offers every installed PAM and 0 to 2
  bulges of each type, its note says what its search builds, and the PAM picker of a PAM-less
  index is not shown there.
- **Settings' Build an index locally pairs a VCF dataset with its genome.** It offered every genome
  for a dataset whose genome Settings recorded when the dataset was added, and a build of the
  dataset on another genome ended in the enricher's crash (`std::out_of_range`, SIGABRT). Choosing
  such a dataset selects its genome, the one the form then offers, and a build of the dataset on
  another is refused, naming its genome. The form reads that record for a dataset it offers alone: a
  request can send any value. Covered by `PostProcess/test_web_bulge_notes.py` and
  `test_web_shell_safety.py` (in the image).
- **A job an identical search is sent to keeps its log.** Submit gave the finished job's "Job Done"
  line today's date (its results are kept 3 days from it) by writing the log back without its last
  line, the report's, and with a second "Job Done" and no line end; it changes the date of that line
  alone.
- **The search form offers a variant dataset installed as an index alone under its own genome, and
  by its name.** It read the dataset off the index's name without the genome before the `+`, so an
  index of another genome, of a dataset named after this one, was offered too, and it showed each
  underscore of the dataset's name as " + ", as for a merged panel of two datasets (`my + vcf` for
  `hg38_my_vcf`).
- **A Ctrl-C ends a command in one line.** crisprme.py ended in a `KeyboardInterrupt` traceback; it
  says `crisprme.py <command> interrupted (Ctrl-C)`, for complete-search with the folder the run
  wrote into, and still ends by the signal (status 130 in a shell). The pipeline's own stages, which
  the same Ctrl-C stops, leave theirs in the run's `log_error.txt`, as before.
- **A source or Bioconda install's self-test prints no warning the image does not.** Every
  anonymous download of the public data printed "You are sending unauthenticated requests to
  the HF Hub", a server warning that huggingface_hub logs and the Docker image hides
  (`HF_HUB_VERBOSITY=error`): crisprme.py sets the same level, unless the variable is set
  already. And `install_from_source.sh` printed git's advice about a detached HEAD as it checked
  out the CRISPRitz tag.
- **`--sorting-criteria-scoring` is used.** The merge of close targets chose the criteria of the
  CFD and CRISPR-Bulge merges by a variable nothing set, so every merge took
  `--sorting-criteria` and `--sorting-criteria-scoring` did nothing. The CFD and
  CRISPR-Bulge merges take it now; its default is what they took, `mm+bulges,mm` (it said
  `mm+bulges`), so a search with neither flag, and every web search, merges as before. On chr22
  with HGDP + 1000 Genomes (three guides, NGG, 4 mismatches + 1 + 1 bulge, per-sample), a search
  with neither flag wrote the same 2,023 rows, byte for byte, as the code before the change,
  and one with `--sorting-criteria-scoring bulges` 82 of them otherwise; both with nothing on
  stderr.
- **build-index-only refuses, before it enriches anything, a VCF the enrichment cannot read.**
  `crispritz add-variants` takes each VCF's chromosome from the last part of its file name that
  holds `chr` and reads the genome's FASTA file of that name, so a multi-chromosome VCF whose
  chromosomes are named without `chr` (`1` on a `chr1` genome, `Contig1`, `NC_000913.3`), which
  the build split under those names, a VCF named so by chance (`nochr.vcf.gz`), and one of a
  chromosome the genome has no FASTA of (another genome's dataset) each ended in `ERROR: cannot
  open <genome>/<name>.fa` and "Genome enrichment (add-variants) failed", the split one after
  splitting the dataset in place. Each is one ERROR that says why and what to do, and
  the dataset is left as it was.
- **The Settings uploader shows a refusal in red.** An upload refused (`Error: ...`), one that
  failed, and "Choose a file first." were grey, as the progress and the success are, so a
  refusal read as if all were well; they take the red of the
  Settings cards' messages.
- **The advice for a merged panel's missing sample list names the list that is missing.** Submit
  makes a merged panel's list (`hg38_1000G_HGDP`'s) from the lists of the datasets it merges;
  with one of them missing, and no VCF folder of the panel, the note and Submit said to add the
  VCF dataset `hg38_1000G_HGDP` again in Settings, a dataset never added. They name the
  missing list (`samplesIDs/hg38_HGDP.samplesID.txt`), and how to get it.
- **A genome folder holding a FASTA file of one sequence named otherwise is refused before the
  search.** A search takes each file for the sequence it is named after, so it found the
  off-targets of `walkone.fa` holding `>chr1`, dropped them all, and ended saying that none
  survived post-analysis and to check the folder with `genome_layout.py`, whose check, which
  the search runs first, passed the file; complete-search's input check only warned that
  results "may be dropped". The check, the search that runs it first (a web search too)
  and the input check now refuse such a `.fa` file, saying to name it after its sequence with
  `genome_layout.py --split`, as build-index-only already did; a `.fasta` file, which no
  search reads, is still only named.
- **`crisprme.py web-interface --port <N>` serves on another port.** The server listened on
  8080 alone, so where another program held it, as on a shared node, an Apptainer or source
  install could not start it (Docker maps another with `-p`). Its start message, and the
  link of a notification e-mail, name the port.
- **`docker stop` stops a CRISPRme container at once.** Its first process, crisprme.py, had no
  handler for the SIGTERM a stop sends, so `docker stop` waited its 10 s and killed the
  container (exit 137): the image's stop signal is SIGINT, which crisprme.py takes as a
  Ctrl-C (the web interface stops its server and exits 0). Measured with the 2.8.1 image, run
  with each signal: 10.2 s against 0.5 s.
- **The Docker image is built on a pinned base.** `FROM mambaorg/micromamba` took whatever image
  was latest the day of the build; the Dockerfile names the tag and the digest of the one
  2.8.1's image was built on (micromamba 2.10.0, Debian 13).
- **A search refused for want of a reference index under `--index-path` names an all-`N` index
  there that records no side, and how to use it.** Such an index of a width but 3 and 8 is not
  taken for a 3′ PAM (a search before 2.8.1 built one of any width from a 5′ PAM file), and
  `build-index-only` records no side over it, so one really built for a 3′ PAM could only be
  rebuilt; without `--prune-pam` the refusal did not name it at all. It names it
  either way, and says that a name of the 2.10.0 form records the side: `mv
  .../NNNN_3_hg38 .../20-NNNN_3_hg38`, for the guide length its trees were built for, after
  which the search takes it.
- **complete-search stops at once when no temporary folder can be written.** With none
  (`docker run --read-only` without `--tmpfs /tmp`), a search ended with exit 0, CRISPR-Bulge
  scores of -1, no report zip and a WARNING in its error log alone (TROUBLESHOOTING §1 said
  so). It says, before it makes anything, which folders it
  tried, and to set `CRISPRME_TMPDIR` to a writable one or give the container a `/tmp`. A
  folder set with `CRISPRME_TMPDIR` or `TMPDIR` is taken, the working folder included (`docker
  run --read-only -w /DATA -e CRISPRME_TMPDIR=/DATA` runs to its report, its rows those of
  2.8.1); the working folder is not taken when nothing names it, as the scorer and the report
  do not run in it.
- **complete-test is not stopped by the empty results folder a refused search leaves.**
  complete-search makes its output folder, and a refusal of its pre-flight leaves it empty: the next
  complete-test stopped on it, "Complete-test already run once", until the user removed it. An empty
  folder holds no earlier run's results, and complete-search takes one: only a folder with something
  in it stops complete-test now.
- **The base-editing window of BED lines answers no server error.** The form recomputes the
  window's options at each change of the guides, and for genomic coordinates it raised with no
  genome selected (a fresh data folder after Load Example), on a chromosome the genome has no
  FASTA of, on coordinates past its end and on a line short of its three fields: each an HTTP 500
  and a callback error in the browser's console. It offers no window for them, as
  for any line Submit then refuses, saying why.
- **`complete-test --chrom` fetches a chromosome but chr22 from Hugging Face too.** The data repo
  holds every hg38 chromosome gzipped (`genomes/hg38/<chrom>.fa.gz`) and chr22 unpacked as well, and
  complete-test asked for the unpacked file alone, so every other chromosome came from UCSC. It
  takes the gzipped one from the Hub when the unpacked one is not there, and UCSC stays its source
  when neither is: chr21 came from the Hub, 47,644,190 bytes, as from UCSC.
- **A FASTA whose last line has no line end is refused, and `genome_layout.py --split` ends it
  with one.** The index build drops a last line with no LF, with no error: a sequence written on
  one line lost all its off-targets, and a 60-wrapped chr1 whose last line held a guide's
  on-target gave no row with 2.8.1, and a search with bulges failed (no `.bin`); `--split`,
  which every genome download and Settings upload runs, deleted lone CRs past the first lines,
  which left one long line with no LF. The check a search
  runs first, complete-search's input check and build-index-only refuse such a file (one byte
  a file), saying to run `--split`, which writes a CR between bases as a line end and ends
  every file it writes with LF; after it, the same search found the on-target, with and
  without bulges.
- **The advice for a dataset with no sample list names a VCF file that cannot be read.** A
  Settings build writes the list from the header of every VCF file of the dataset, and writes
  none when one has no readable header (a file cut short, or no VCF); the note and Submit said
  all the same to build the index in Settings, "which writes the list". They name the file,
  and say to add the dataset again with it whole, or to add the list.
- **A variant search under `--index-path` whose library holds no reference index it can use
  stops before it enriches the genome.** The search script stops on such a library, but only
  after its first step, the enrichment of the genome with the dataset's variants, hours on
  hg38: complete-search stops first, in one line, when that step would run (the
  dataset's VCFs here, no enriched genome, no variant index that serves the search). A
  reference search, which reaches the script's refusal at once and says what the library holds,
  is left to it, and so is a library where a run is building an index, which the script waits
  for. It names the index to download as the script's refusal now does (below).
- **A search refused for want of a reference index under `--index-path` names one to download
  that is published.** The refusal said to download `<PAM>_<N>_<genome>` with N the search's
  bulges + 1: `NRR_2_hg38` for a search of 1 DNA and 1 RNA bulge, the default, where every index
  published is of N = 3, so the download it advised stopped on `No index 'NRR_2_hg38' found`. It
  names the one of N = 3 for up to 2 bulges, under the name of 2.10.0, which says the guide length
  and the side (`20-NRR_3_hg38` for a 20-nt guide), "if it is published", as the refusal for want
  of a variant index does, and its other route, to run without `--index-path`, names
  what such a search does since 2.10.0: it takes an index of the working directory's library,
  pruned to the PAM where only such a one serves it, and builds one from the genome where none
  does (it said that it builds one). On chr22 with HGDP + 1000 Genomes, both refusals of a search of
  1 + 1 bulge under an empty `--index-path` name `20-NRR_3_hg38`, the reference index of the
  index set that the rebuild for 2.10.0 publishes in `lucapinello/crisprme_plus_indices`
  (2.8.1's of N = 3, `NRR_3_hg38`, is in `lucapinello/crisprme-data`); no repo holds an
  `NRR_2_hg38` (`download` stops on it), nor an `NGCG_3_hg38`. Covered by
  `PostProcess/test_index_resolution.py` and `test_bulge_cap.py`.
- **A variant index of `--index-path` whose dictionaries are not in the working directory is
  named.** complete-search said "No prebuilt variant index found" for a dataset whose variant
  index the library held: it says that the index is there, that a search reads the
  dataset's dictionaries, sample list and VCF folder from the working directory, and to run the
  search from the folder that holds them.
- **`crisprme.py` with no argument makes no folder.** It prints the help, and made the seven
  folders of a data folder (`Annotations/`, `Dictionaries/`, `Genomes/`, `PAMs/`, `Results/`,
  `VCFs/`, `samplesIDs/`) wherever one ran it to read it; README §1.1.2, which said so,
  says that it makes none. Covered by `PostProcess/test_complete_search_flags.py`.
- **The web form names the VCF file a search cannot read in a folder of several.** A search of a
  dataset with no variant index for the PAM prepares the variant genome from its VCF folder, which
  takes each file's chromosome from a `.chrN.` part of its name, and the note under the bulges and
  Submit refused a folder with any file named otherwise, saying that "the dataset's VCF is a single
  multi-chromosome file", also of `walk.chr1.vcf.gz` and `walk.chr2.vcf.gz` beside `merged.vcf.gz`.
  They say that the folder holds `merged.vcf.gz`, whose name says no chromosome; a dataset of one
  such file is refused as before. Covered by `PostProcess/test_web_bulge_notes.py` (in the image).
- **The docs say what a run writes.** The web user guide defined an ALT row (`REF/ALT_origin`) as
  one "created by a variant allele", which the results page's caption contradicts: it is a variant
  alignment, of a site a variant creates (`Not_found_in_REF` `y`) or of a reference site it
  changes. METHODS put targets-scoring's CFD-only banner "in its log", which it
  prints on stdout, where a search's `log_verbose.txt` holds it. The README and
  complete-search's help said that "the CRISPR-Bulge columns read -1" in a CFD-only run, whose
  CRISPR-Bulge risk score, ALT less REF, reads 0. And no text said that a line of the
  SNP+indel companion (`indel_snp_cooc.tsv`) lists the first 50 of its carriers by name, which
  its count takes all of: the README and METHODS say so. Covered by
  `PostProcess/test_defaults_and_index_flex.py`.
- **The Graphical Reports selector offers the totals of mismatches and bulges the search has.**
  It offered 0 to the mismatches + `Max_bulges`, an index dimension (max(DNA, RNA) + 1 as the
  web writes it, max(DNA, RNA) as complete-search does), and opened on the largest, where the
  search draws the population plots of 0 to its mismatches + DNA + RNA bulges: a web
  search of 4 mismatches and no bulge opened on 5, which has no plot ("No result found for this
  combination of mismatches and bulges"), and a web search of 4 + 2 + 2 could not select its
  sites of 8, nor a complete-search of 4 + 1 + 1 its sites of 6. It offers 0 to mismatches +
  DNA + RNA, up to the cap on them together (Max edits, `--max-total-edits`), and opens on that; a
  job written before the DNA and RNA lines of its parameters is shown as before. On chr22 with
  HGDP + 1000 Genomes, a complete-search of 4 + 1 + 1 drew the plots of totals 4 to 6, and its
  selector offered 0 to 5 and opened on 5: it offers 0 to 6 and opens on 6. Covered by
  `PostProcess/test_web_results_links.py` (in the image).
- **The report of a search of two or more variant datasets names them all.** A search of a
  `--vcf` list of two names its results file after the last dataset alone, and its report
  named that one in its header, inputs card and run manifest, with that dataset's registry
  panel and counts. The report reads the datasets from the copy of the list the
  search keeps in its result folder: it names each (`1000G, hgdpx`), credits no one registry
  with the run's counts (its panel is the samples the search ran with, each under its
  dataset), and says that each variant's frequency is that of its own dataset's panel, as
  each dataset is searched with its own. A search of one dataset, or a result folder of an
  earlier release, is reported as before: `generate-report` of a chr22 search of HGDP + 1000
  Genomes gives the same labels and registry counts with its list of one dataset, and names both
  datasets, crediting no registry, with a list of two. Covered by
  `PostProcess/test_generate_report.py`.
- **The report of a search with no variant dataset fits a personal haplotype too.** It said
  `none (reference genome only)` and "Sites in the reference genome", also in the report of
  each haplotype of assembly-search, a search of a personal genome: it says `none
  (no variant dataset searched)`, and "Sites in the genome searched (hg38)", with the name the
  search gives the genome: `WALK01_paternal_575e5055` in the paternal report of an assembly-search
  of the walkthrough's bundle. Covered by `PostProcess/test_generate_report.py`.
- **The report of a search that computed no score says so in place of its score tables.** A
  Cas12a search, or one of any PAM on the 5′ side, computes neither CFD nor CRISPR-Bulge, and
  its report printed the risk card's CFD bands and Section 4's CFD tiers, each 0, and the
  CRISPR-Bulge and CFD sentences of the recommended panel: read as "no site at risk", where
  the panel was chosen by mismatches and bulges alone. The card and Section 4 say
  that neither score is computed for the nuclease and that the panel is chosen by mismatches
  and bulges, and the panel's note says how; assembly-search's combined report too. A scored
  search's report is unchanged. A Cas12a (`TTTV`) search of chr22 with no bulges reports so.
  Covered by `PostProcess/test_generate_report.py`.
- **`download --what index` brings again the dictionaries an installed variant index has
  lost.** A search of a variant index whose dictionaries were gone
  (`Dictionaries/registry_<dataset>` or `dictionaries_<dataset>`, and `log_indels_<dataset>`) said
  to download the index again,
  and complete-search's check said to download it, but the download took the index for
  installed, as its folder, its INDELS index, the reference index and the genotype store were
  there, and did nothing. It counts the dictionaries a search reads as part of the
  install, and brings them with the rest of the index's archive. The search's advice names the
  command, and says that in the web app, whose Settings page downloads no index that is
  installed, the index is removed there first. With the Hub offline, a download of
  `NRR_3_hg38+hg38_HGDP1kGP` over an install of it without the dictionaries said "already
  installed" before, and goes to fetch it now. Covered by `PostProcess/test_crisprme_hf.py` and
  `test_index_resolution.py`.
- **assembly-search searches a haplotype again when its FASTA files changed since its
  result.** A run of the same `--output` reused a finished haplotype search whose parameters
  and genome folder were the run's, whatever the folder held: after a bundle was imported
  again under the same path with other FASTA files, the result of the old sequence was
  reconciled. Each haplotype's result records the genome it was searched from (the
  folder and the fingerprint of its FASTA files, as an index records it), and a run reuses it
  only while the genome is that one; a result of CRISPRme 2.8.1 or earlier, which records
  none, is searched again. An assembly-search of the walkthrough's bundle, run again after a base
  of the maternal on-target was changed, reused the paternal result and searched the maternal
  haplotype again (one perfect match, not two), where the code before reused both. Covered by
  `PostProcess/test_assembly_haplotype_genomes.py`.
- **A search keeps no INDELS index it built while build-index-only put the SNP codes on the
  fake-indel genome.** build-index-only marks that genome unfinished only just before the
  first FASTA it changes, so a search past its check of the mark before then built its INDELS
  index from the FASTAs not coded yet, and every later run kept it, blind to a SNP beside an
  indel on them. An INDELS index during whose build a FASTA of the genome changed, or
  after which the mark is there, is not put in place: the search stops, saying to let that
  run finish and to run the search again, which builds it from the coded genome. Covered by
  `PostProcess/test_index_resolution.py`.
- **The top-1000 plots of a run with no score name no perfect match they do not star.** Where
  the score was not computed (a nuclease of no SpCas9 family, or a run without the scorer),
  its column holds -1, and the stars of the perfect matches were drawn there, below the axes,
  while the legend listed them. A perfect match is starred, and in the legend,
  only at a score of its own; the plot of the count of edits stars them as before. The
  results page's plots and the Personal Risk Cards' alike: the CFD plot of the Cas12a search above,
  whose one site is its on-target, names no perfect match. Covered by
  `PostProcess/test_top_plots.py`.
- **The web's per-sample option, its word on a sites-only dataset and the report's advice say
  what a web user can do.** The search form disabled Per-sample for a genotyped dataset whose
  index is not built yet (listed as "genotyped, samples not indexed") saying that it "needs a
  genotyped panel"; the note under its bulge options, and Submit's refusal, said of a sites-only
  dataset that only an allele-frequency registry reports its variants, "as the shipped hg38_mega
  index has (docs/DESIGN_mega_index.md)", a file of the repository a web user cannot open; and
  the report of a population-level search said to re-run it with `--per-sample` alone, a flag a
  web search cannot pass, as it named commands alone to get the tiers of a dataset
  without them, and to bundle what its slim zip leaves out (the variant-created list and subset,
  the complete raw integrated results, the windows near the top-ranked sites, an
  observed-haplotypes companion over the size gate). The option
  says that the dataset's samples are not indexed yet, and to build its index in Settings; the
  note and the refusal name the hg38_mega index published on HuggingFace, which Settings
  downloads (under Download a prebuilt index); the report names the web form's Per-sample
  analysis beside the flag in both sentences that tell the reader to re-run the search per-sample
  (the Search mode row, and the caption of a population-level search's variant combinations),
  Settings' Build an index locally and Download a prebuilt index
  beside the commands that get the tiers, and the form's Include the full report beside
  `--report-full` in every sentence that names it (the website's example report with them).
  The report of a population-level search of chr22 with HGDP + 1000 Genomes holds both
  per-sample sentences and all four `--report-full` ones, each with the form's option beside
  the flag. Covered by
  `PostProcess/test_web_shell_safety.py`, `test_web_bulge_notes.py` and
  `test/web/test_settings_vcf_datasets.py` (in the image), and `test_generate_report.py`.
- **build-index-only refuses an INDELS index in place that lacks the sub-indexes it builds.** It
  said "Indels index already present", then "Variant index ready" at exit 0, of any INDELS index
  under its name: one copied in part, or one where a search before 2.8.1 had put the sub-indexes
  of a PAM-less index it served (`NNN_2_fakechr1` in `NRG_2_<genome>+<dataset>_INDELS`), each of
  which every search with bulges refuses (such a folder was found left over in a working
  directory).
  It now looks for the sub-index of each chromosome whose fake-indel genome holds indels (none is
  due for a contig with an underscore in its name, or a genome of headers alone), and stops with
  an ERROR that names the ones missing, what the folder holds, and how to build it again. With
  the real engine on a synthetic dataset, a run over that folder of `NNN_2_fakechr1` and
  `NNN_2_fakechr2`, or with `NRG_2_fakechr2` gone, ended 0 before and ends 1 now, and a search
  with bulges refuses the same folder; once it is removed, the build makes it whole. On chr22 of
  HGDP1kGP, the published `NRR_3_hg38+hg38_HGDP1kGP` with its `NRR_3_fakechr22` renamed
  `NNN_3_fakechr22`, or gone, is refused the same way, as a search with bulges refuses it, and is
  present again once named back. Covered by `PostProcess/test_build_index_only_atomic.py`.
- **CI keeps the logs of a job its time limit cancels, and the checks of what the workflows run
  read no comment and see every skip.** validate-benchmarks uploaded its logs on `failure()`
  alone, so a job that up to three tries of every benchmark took past its 120 minutes, which
  cancels it, kept no log of what failed: it uploads them on `cancelled()` too.
  `test_ci_workflows`' checks that every test module is named in a workflow, and that each
  function-based one runs as a script, read the workflows' comments too, where unit-tests.yml's
  paths comment names a dozen modules: with the line that runs `test_dash_output_props` gone, the
  first still passed. Its check that the light job runs the flag-gate scans looked
  at a skip of their classes alone, and passed with one of their tests skipped.
  Both fail on those now. And `test_history_page_assembly` reads the page with its file closed
  (it printed six ResourceWarnings). Covered by `PostProcess/test_ci_workflows.py`.
- **The docs say what the self-test's opt-out saves, where an empty `_INDELS` comes from, and how
  common two indels in cis are.** The README, the benchmark README and the registry called
  `CRISPRME_SKIP_HEAVY=1` an opt-out "for very small machines", which reads as one for a machine
  short of memory: the run's peak is the variant enrichment, which every benchmark needs, so it
  saves time on a slow machine, not memory, as they now say. RELEASE_CHECKLIST's archive gate (T-40)
  said that a present-but-empty `_INDELS` is always a broken build; a dataset whose every indel is
  on a contig with an underscore in its name gets one from a build that ends well, and the gate
  names it beside the broken build, neither to be published. FUTURE_WORK §3 called two or more
  indels in cis common, "~17–19% of real indel off-targets": it says that this is the raw count,
  mostly repeats, and gives METHODS §8's ~1–2% of indel loci after repeat-masking. Covered by
  `PostProcess/test_ci_workflows.py` and `test_defaults_and_index_flex.py`.
- **The docs no longer say that a reference-only or one-chromosome search fits in 16 GB.** The
  README, the Docker Quickstart, install/README and the website said that a reference-only
  search, or a variant-aware search of one chromosome or region, fits in 8 to 16 GB, on any
  laptop: a claim of August and September 2026, before every allele was coded. In the integration's
  gate runs, during this release's development (indexes CRISPRitz 2.10.0 built of chr22 and of the
  immunoglobulin loci alone; 8 threads), the largest process peaked at 5.0 GiB for the README guide
  on chr22 per sample with NRG, 8.9 GiB with NRR (1.8 times NRG's), 12.5 GiB for three repeat-rich
  guides, and 25.0 GiB for the IGH locus of chr14 alone, the last two with NRG (those runs searched
  no locus with NRR, the default); CRISPRitz's search of a reference index genome-wide took 18.4 GiB
  on 8 threads and 60.2 GiB on 32 (during development), its memory growing with `--thread`.
  RELEASE_CHECKLIST's gate D measured the docs' memory figures again on the published indexes, but
  for the loci alone and the mega's chr14, and README §0 gives those: on chr22 5.1 GiB with NRG and
  9.5 GiB with NRR (1.86 times NRG's), 12.6 GiB for the three repeat-rich guides, the whole of chr14
  with NRR 27.3 GiB, and `complete-search` on the reference index `20-NRR_3_hg38` 17.6 GiB on 8
  threads and 58.0 GiB on 32. METHODS §5 gives the one-chromosome figures of both, each with its
  basis (SaCas9's peak in the development's runs 2.44 to 3.03 GiB from one run to the next); the
  other surfaces point to §0.
- **A carrier is no longer taken off a row for an indel whose FILTER the search skips.** The
  phased indel genotype store (`Dictionaries/indel_genotypes_<vcf>/`, `build_indel_genotypes.py`)
  streamed the VCF without reading FILTER and kept every indel of it, while CRISPRitz's enricher
  skips each record whose FILTER is neither `PASS` nor `.` (those exact strings): no fake-indel
  window, dictionary or tier holds such a record. The indel rows' carrier resolution (a second
  indel inside a target, an overlapping one) and the SNP rows' (a carrier whose haplotype holds an
  indel in the target), and the carrier gate, read that store, so on a VCF with records of another
  FILTER a carrier was taken off a row for an indel no window holds: on the SNP+indel oracle's
  world with the second deletions of its sites O and Q and the insertion of Y1 marked `LowQual`,
  searched through the real CLI with CRISPRitz 2.10.0, a store of every FILTER took S21 and S39
  off the indel rows of O and Q in both modes, and S70 and S72 off Y1's per-sample SNP row (the
  real-data indel check reports the two indel rows' carriers, 14 and 6 gating findings). The
  store now holds only the records the enricher reads (on that world the rows list S21, S39, S70
  and S72, and the check passes in both modes), and its `.done` marker says so after the record
  count (`FILTER	PASS,.`). A store written before has no such line: `build-index-only`, and a
  search that enriches a dataset itself, write it again where the dataset's VCFs are, and a search
  that reads one says so in its `log_verbose.txt`, once per chromosome (`NOTE [indel-snp]: the
  phased indel genotype store of <vcf> on <chrom> was written before CRISPRme 2.10.0 ...`), and
  reads it as before. Every panel published (HGDP + 1000 Genomes and HPRC: FILTER `.`; the
  self-test's 1000 Genomes chr22: `PASS`) holds no such record, so their stores are unchanged.
  Covered by `PostProcess/test_indel_genotypes.py`, `test_search_indel_snp.py`,
  `test_build_index_only_atomic.py` (a store of 2.8.1 written again) and
  `test_indel_overlaid_rows.py` (the note, with the real `analisi_indels_NNN.py`).
- **An indel written on two VCF lines of one REF>ALT is one allele: its carriers on either line
  are its carriers** (every release with the phased indel store). The store keeps a
  line per record, and its three readers (the indel path's, the SNP rows' and the carrier gate's)
  kept the later line's carriers alone, so a carrier only the earlier line listed lost its phased
  genotype: CRISPRme listed it on no row of the indel, or on some of its alignments only, and a
  carrier listed on both lost the slots only the earlier line gave. HPRC chr22 writes 39 indels so
  in one case (and 140 more in two cases: next entry), with 1,400 carrier listings on the earlier
  line only: chr22:36235742 AGGGT>A, 144 carriers on its
  first line and 4 on its second, was listed for one sample, and the 14 carriers of chr22:32763933
  GC>G on its first line alone were missing from its 24-nt alignment's row (a fresh per-sample
  search of three guides over such deletions, 4 + 1 + 1: 300 gating findings of the real-data
  check; the same search with this fix gives none of them, its 6 left being an MNV on one
  carrier's slot at chr22:46469988, which CRISPRme does not read beside a record).
  The readers now merge the two lines as CRISPRitz merges two listings of one SNV: every carrier of
  either kept, a carrier of both with its two calls merged slot by slot where they are phased
  alike, else with the call of more copies, the earlier on a tie (`build_indel_genotypes.
  merge_store_carriers`). On the synthetic world WD (a deletion on two lines, beside the SNV its
  perfect target needs) the rows list S02 and S03 (on the first line alone) and the check passes in
  both modes. No store need be written again. Covered by
  `PostProcess/test_indel_genotypes.py`, `test_snp_row_indel_carriers.py` and
  `test_haplotype_prioritizer.py`.
- **An indel or MNV record is read with its REF and ALT in upper case, as VCF 4.x reads it: two
  lines of one indel written in two cases are one allele, and the carrier gate finds an indel
  written in lower case** (every release with the fake-indel genome; HPRC). CRISPRitz cuts a
  fake-indel window for each line and its indel log names each line as the VCF writes it, while the
  windows hold one sequence (it writes the ALT in place of the REF whatever their case, and the
  search reads the window in upper case). CRISPRme named each window's rows as the log does, and its
  readers of the phased indel store keyed each line as written. So two lines of one indel in two
  cases (HPRC chr22, normalised as CRISPRme builds it against the soft-masked reference, writes 140
  indels so, chr22:23541792 TG>T beside tg>t) were two records: each window's rows listed its own
  line's carriers, and the carriers of one target were split over two rows named in two cases (8,755
  carrier listings on one of the two lines only, 917 carriers on both), which the real-data check,
  reading the two lines as one allele, failed: on a fresh per-sample HPRC chr22 search of two guides
  over such deletions, 4 + 1 + 1, 141 of its 159 gating findings, on three such pairs (126
  `missing-row` and 9 `carrier-missing` at chr22:23541792, 3 and 3 at 17341322 and 34811282; the
  synthetic world WDC, WD with one of its two lines in lower case: 16 gating). And the carrier gate
  reads a row's variants in upper case (`haplotype_prioritizer.parse_variants`) and looked them up
  in a store keyed as written, so an indel written in lower case (1,546 records of HPRC chr22 as
  CRISPRme normalises it) was in no panel: a population-level row naming one alone was labelled
  `single variant (not in the panel)` (17 alignment lines of the two-guide search above, run
  population-level), and one naming it beside other variants `not checked` (C2), though the panel
  holds it. Now the indel path names an indel or MNV record with REF and ALT in upper case
  (`indel_snp_cis.record_name`), and the three readers of the store key each line so
  (`build_indel_genotypes.store_key`): the two lines are one allele, their carriers merged as for
  two lines written alike (above), and the merge folds the two windows' rows into one, which gives
  the ID and the frequency of each line, as it does for two lines written alike. A row of an indel
  written in lower case names it in upper case, in `Variant_info_genome` and
  `Variant_info_spacer+PAM` (`chr22_36126395_CCCTCTCCCTCCTTTCCTTCCTT_C`, which 2.8.1 wrote
  `chr22_36126395_ccctctccctcctttcctTCCTT_c`). An SNV's row names it as the run's dictionary writes
  it (the first line, of two lines of one allele): in upper case on an index of CRISPRitz 2.10.0,
  which reads REF and ALT so and codes an SNV ALT written in lower case, as its VCF line writes it
  on an earlier one, which codes none; CRISPRme's readers of the dictionary read its REF in upper
  case and its ALT as written (Changed: the entries on two records of one REF>ALT and on lower
  case). The synthetic world WDC (WD with one of its deletion's two lines in lower case) now gives
  WD's rows exactly, and the check 0 gating findings in both modes; the fresh two-guide per-sample
  HPRC search gives 18, none at a two-case pair: all are an MNV on a carrier's slot, which CRISPRme
  does not read beside a record (6 sites, 3 blocks each; METHODS section 8), as before (its
  population-level run: 6, the same class). Its population-level rows differ from before only in the
  case of their `Variant_info` and in `Other_motifs`, which counts the two windows' copies of one
  target once (430 to 428 at chr22:23541773). The README guide's HPRC searches (both modes, and on
  the unphased copy) name no indel written in lower case and are byte for byte as before. Covered by
  `PostProcess/test_indel_snp_cis.py`, `test_indel_genotypes.py`, `test_snp_row_indel_carriers.py`,
  `test_haplotype_prioritizer.py`, `test_indel_overlaid_rows.py` (the real `analisi_indels_NNN.py`
  on a deletion written on two lines in two cases) and `test_validate_inputs.py`.
- **An MNV written on two VCF lines is one allele on the indel path too, and so is an indel on two
  lines where no phased indel store is installed: a target with a SNP code in its window lists the
  carriers of both lines** (every release with the SNP overlay of the fake-indel genome). The
  phased indel store holds indels only, so the indel path reads an MNV's carriers from CRISPRitz's
  indel log, phase unknown, as it reads an indel's where no store is installed. The log gives each
  line a fake-indel window with its own line's carriers, and the indel path cached a record's
  carriers by its name, which the windows of its two lines share (in one case, and in two since
  the record is named in upper case, above): the second window read the first's, so a carrier
  only the second line listed was on no row of a target with a code in its window. Now the
  record's carriers are those of every line of the log (`analisi_indels_NNN._log_carriers`). On
  the synthetic worlds WMNV2 and WMNV2C (an MNV that restores a perfect target, on two lines, in
  one case and in two, with another sample's SNV in its window) S03, on the second line alone,
  is now listed on the CFD-1.0 row and on its bulged alternative, and the check gives no gating
  finding in either mode (17 per sample and 3 population-level before); on the synthetic world WD
  (a deletion on two lines) with its store removed, S04, on the second line alone, is listed on
  the perfect target's row too. No published panel's chr22 has an MNV on two lines (HPRC's
  genome-wide indel logs hold 8, each in one case). A search that reads a genotyped dataset's
  indels with no phased store (an index built with `CRISPRME_INDEL_SNP=0`, or a store whose
  compile failed) now says so in its `log_verbose.txt`, once per chromosome (`NOTE [indel-snp]:
  no phased indel genotype store of <dataset> on <chrom>: ...`), as it notes a store written
  before 2.10.0; the real-data check refuses such a run (above). Covered by
  `PostProcess/test_indel_overlaid_rows.py` (the real `analisi_indels_NNN.py`: an MNV on two
  lines, in one case and in two, a deletion on two lines without the store, and the note).
- **The indel path of a classic install reads an SNV's ALT as written: a carrier of an ALT
  written in lower case, which CRISPRitz does not code, is no longer listed on a target of the
  coded ALT** (since 2.8.1; an install without the Tier-1 store, such as an index built without
  `--samplesID`). Where an indel's fake-indel window holds a SNP code, the indel path reads
  each carrier's SNP alleles from the Tier-1 store, keeping the ALTs A, C, G and T, or on a
  classic install from the per-sample dictionary (`indel_snp_cis.parse_dict_value`), which
  read the ALT in upper case. CRISPRitz 2.9.1 (and 2.10.0 before its case rule) codes no ALT
  written in lower case but lists it in its dictionary, so a line C>g beside C>G at one position
  was read as a second line of G: its
  carriers were listed on targets of G that their genome does not hold, and G took the ID and
  AF of the more frequent of the two lines. On the synthetic world WLOWALT (a deletion whose
  target C>G makes perfect, the line C>G and the line C>g each with two carriers; S05 holds the
  deletion on both slots and g on the first) a classic install listed S01 and S05 on the
  deletion's CFD-1.0 row, and a Tier-1 install S01 alone; the reader now keeps the ALT as
  written, which its base filter drops as the Tier-1 path does, and both installs list S01
  alone, their rows the same. On an index of CRISPRitz 2.10.0, which reads REF and ALT in upper
  case, the dictionary holds the one entry C,G with the carriers of both lines, and both installs
  list S01 and S05, as the VCF gives (Changed, the entry on lower case). The real-data check
  refuses a run whose VCF holds an SNV ALT in lower case on a genome that does not code it
  (above), so it judged no such row there. No published panel holds an SNV whose ALT is written
  in lower case (HGDP + 1000 Genomes, HPRC and mega). Covered by
  `PostProcess/test_site_alleles.py` and `test_indel_overlaid_rows.py` (the real
  `analisi_indels_NNN.py` on a Tier-1 and a classic install of that world).
- **An indel row whose first base is one an insertion adds is placed at the insertion**
  (every release with the fake-indel genome; both modes, any PAM).
  - The engine reports where the target's first aligned base (the leftmost, on either strand)
    is on the indel's haplotype. A base an insertion adds has no reference coordinate, and the
    row took the haplotype's: 1 to len(ALT) − len(REF) bases past the insertion's anchor. Its
    REF alignment, `CFD_score_REF` and REF seed counts were read there, from reference bases the
    target does not hold.
  - Such a row now starts at the insertion's anchor (its VCF POS; POS − 1 in the 0-based
    `Start_coordinate`), and its REF is read from there. Its ALT begins mid-insertion (on the
    − strand, shown reverse-complemented, it ends there), and its REF begins with the anchor
    base, which the target does not hold (on the − strand it ends with its complement); past the
    insertion the two are out of register by the number of inserted bases the target holds,
    less one (METHODS, "A row that starts inside an insertion").
  - Its first base on the haplotype, which `Variant_info_spacer+PAM` counts from and the merge
    places it by, is read from its bases (`indel_snp_cis.row_first_base`): the first place on
    the haplotype with the row's variants where they are the target's and that holds every SNP
    alt the row names, else the first place they fit. In a repeat the same bases can also read
    from an earlier added base without a SNP alt the row names, which is another row's target:
    read there, a synthetic GGT repeat through the real CLI (two units added, an SNV that
    extends the repeat; 4 mismatches and 1 DNA and 1 RNA bulge, and 2 and 2, per sample) placed
    its row of the insertion and the SNV 3 bases short, the SNV numbered past the end of its
    23-base target (`1A>AGGTGGT,25A>G` for its 22nd base). No row of this release's 17 chr22
    gate runs (0 of their 108,505 indel row blocks naming an insertion and SNPs), of the 2 + 2
    search of seven guides or of the VEGFA site 3 searches is placed otherwise by the two
    readings. The real-data check reads such a row at the same place (`row_target`,
    `row_first_k`).
  - README guide, HGDP + 1000 Genomes, NRG, 4 mismatches + 1 + 1 (2.8.1 code): genome-wide,
    per-sample, 229 highest-CFD rows (233 rows in any block) of 170,660 started so, a median of
    8 and up to 229 bases past the anchor, 95 of them on a tandem duplication; none at CFD ≥ 0.2
    (highest 0.155); and 151 of 468,715 alternative alignments. Population-level: 232 rows.
    chr22 alone, released 2.8.1 image against 2.10.0's post-analysis on it (CRISPRitz 2.9.1, index
    format 1): NRG, per-sample, 4 rows move to their anchor (17434488 (+) → 17434485, 21052642 (−) →
    21052639, 29300189 (+) → 29300175, 32435001 (−) → 32434998), their REF alignment and REF seed
    and non-seed counts with them, and at 32434998 `CRISPR_BULGE_score_REF` and
    `CRISPR_BULGE_risk_score`; population-level 3, 21052642 joining 21052638's site (above); NRR,
    per-sample, 11 (8 integrated rows and 3 alternative alignments, among them 44115947 (+), which
    now starts at 44115944 or 44115946, the anchors of two long insertions it lies in). Every other
    row is unchanged but for the columns the other fixes and the merge above change, a gene distance
    that moves with a start, and the SNP rows and carriers the SNP-row fix above takes off. The
    self-test (`complete-test --chrom chr22 --vcf_dataset 1000G`, then `validate-test`: 6 passed, 0
    failed, 0 skipped): in `cas9_sg1617` 2 of 632 rows move (21052642 → 21052639, whose SNP goes 24
    → 22, and 17434488 → 17434485); its other 630 rows and the other benchmarks' tables are
    unchanged.
  - Found from a 2.8.0 alternative alignment at chr22:22322768, the 7th base of
    G>GCAATCATTAT at 22322762. That row also paired the insertion's only carrier with four SNP
    alleles other individuals carry, which 2.8.1 already fixed: the row is gone.
- **An indel row's variants are numbered along its target in `Variant_info_spacer+PAM`**
  (every release; both modes, any PAM).
  - A SNP row numbers each variant by its distance from the row's start along the reference. An
    indel row did the same, but its target is bases of the haplotype carrying its indel, which
    holds the bases an insertion adds and not those a deletion removes: a SNP past an insertion
    was numbered len(ALT) − len(REF) bases short on the + strand (long on the − strand), one
    past a deletion as many long (short; the PAM's last base of a 23-base target read 24). So
    was a SNP on a row starting inside an insertion, which 2.8.1 placed at its first base's
    place on the haplotype (the SNP+indel oracle's Z3: 4 for 13), and one whose POS was before
    that place was numbered as a variant before the row's first base, 1 on the + strand and the
    last on the − strand. The indel's own number, at its POS base, was right.
  - Each variant is now numbered along the target on that haplotype, as a SNP row numbers it
    on the reference (METHODS, "`Variant_info_spacer+PAM`"); an insertion a row starts inside
    keeps 1 on the + strand, the last on the − strand. chr22:21052639 (−) above: its SNP
    G>A at 21052641 is numbered 22 (the target's 21st base: on the − strand an RNA
    bulge adds one, as on SNP rows), which 2.8.1 clamped to 24.
  - chr22, README guide, released 2.8.1 image against 2.10.0's post-analysis on it (CRISPRitz 2.9.1,
    index format 1): NRG per-sample 2 rows (21052639 (−) and 33013162 (−), a deletion and two SNPs
    past it: 17, 13 → 18, 14), population-level 1 (33013162), NRR per-sample 6 (also SNPs past a
    deletion at 12298466 (−), 32526400 (+), 25271097 (+) and 34192005 (+), the last one read 26 in a
    24-column target, now 21). Genome-wide, 2.8.1's tables of the NRG searches numbered as 2.10.0
    numbers them: README guide, per-sample, of the 5,951 rows whose highest-CFD alignment holds an
    indel, 239 change (165 with a SNP past a deletion, 57 past an insertion, 17 starting inside
    one), and 81 of 2,710 such alternative alignments; population-level, 231 of 5,923; TRAC guide,
    per-sample, 135 of 2,949 and 34 of 1,885. No SNP or MNV row changes.
- **`PAM_creation` of an indel row whose PAM holds bases an insertion adds, or a deletion's
  junction, is judged wherever in its repeat the VCF writes the indel** (every release; both
  modes, any PAM).
  - Up to 2.8.1 such a PAM was judged on the REF alignment's bases, read from the row's start.
    That is the reference PAM beside the protospacer only where the protospacer runs from the
    start to the PAM. On the − strand with a 3′ PAM (the + strand with a 5′ one) the start is
    the PAM's far end, and the bases read were len(ALT) − len(REF) bases from the PAM's place
    beside the protospacer: across a deletion's junction they held the deleted bases, the PAM
    of another protospacer (README guide, HGDP + 1000 Genomes: chr22:21056178 (−), CT>C at
    21056179, read CTC, GAG on −, where the reference holds TCT, AGA on −, beside its
    protospacer: NA, now AGG); past an insertion's anchor, the anchor and the bases after it
    (chr3:154367344 (−), C>CCT: AGG, where the reference holds GGG beside the protospacer, now
    NA; chr22:21052639 (−), T>TCACC: TGG, the reference holding CAG there, now NA). A row that
    starts inside an insertion was read from its first base's place on the haplotype, past the
    anchor, reference bases its target does not hold (with NRR, chr22:44115947 (+), wholly
    inside a 37- or a 33-base insertion: NA, now TAA at 44115944 and 44115946).
  - The PAM is now judged on the row's haplotype, the reference with the row's own variants,
    over every placement of its indel that keeps that haplotype: an insertion's bases rotated
    through its repeat, a deletion's junction moved through it (the VCF writes either at the
    left end of its repeat). A placement that leaves the PAM on reference bases: the bases it
    sits on there, which are its own (not created) but for a SNP alt of the row, read as the
    reference base it replaces. Else, a PAM that every placement makes wholly of the inserted
    bases: an additional PAM, created, even where the reference holds a valid PAM beside the
    protospacer (below). Else a placement that leaves the protospacer's base
    touching the PAM on a reference base: the reference PAM beside it. Else, an insertion that
    holds that base wherever it sits: created. A complex record, which replaces REF bases and
    adds bases or loses some (A>T and inserted bases after it: HPRC writes many insertions so),
    is its replaced bases, read as the REF bases they replace (as a SNP alt is), and its added
    or lost bases, placed as an insertion's or a deletion's. A row whose REF alignment is its
    ALT is never created; a PAM with a bulge, or holding an MNV's ALT bases, keeps the REF
    alignment's (for an MNV, the reference under it). A row that stands for two copies of one
    target inside one insertion is created when either copy's PAM is (the insertion added that
    copy, with a PAM it made). METHODS, "`PAM_creation`".
  - The answer does not depend on where in its repeat the VCF writes the indel. Read where it
    writes it, at the anchor where a row that starts inside an insertion now starts, a repeat
    unit inserted beside a reference PAM would put inserted bases in a PAM the reference
    holds; placed further right, the PAM is the reference's own: NA, as in 2.8.1 (with NRR,
    chr22:25415044 (−), the same alignment as its site's reference row; with the TRAC guide
    (CTCTCAGCTGGTACACGGCA), chr22:49196564 (−) and the row of 50193928 (−); genome-wide, README
    guide, per-sample, 48 alignments that start inside such an insertion). A tandem
    duplication of a PAM's bases after a reference protospacer is not created
    either (TRAC guide, the alternative alignment of chr22:20586277 (+), on the anchor of an
    insertion of two more copies of the 16-base unit the reference repeats after it, the same
    alignment as its site's reference row).
  - **An additional PAM is created.** A PAM that every placement of its
    insertion makes wholly of inserted bases is a PAM the reference does not have there, and
    a site the search reports within its mismatches and bulges is a site the insertion made:
    created, even beside a protospacer the reference holds with a valid PAM (an inserted TGG
    before the reference's AGG: TGG). The placement-invariant exception stays: an "inserted"
    PAM that a placement puts on the reference's own bases (a tandem duplication of the PAM)
    is not created, and a PAM partly made of inserted bases in some placement, or across a
    deletion's junction, is still judged by the reference PAM beside the protospacer, one wholly
    inserted where the VCF writes it but partly on a reference base one placement along too
    (TRAC guide, an alternative alignment at chr21:46302051 (+), CFD 0.019: TAG inserted before
    the reference's TGG, whose T repeats the insertion's first base, reads NA). Judged by the
    reference PAM beside the protospacer, as the rest of the rule judges a PAM partly inserted,
    a wholly inserted PAM beside a valid reference PAM would read NA, the site having existed
    before the insertion. Genome-wide, on 2.8.1's runs of the README guide and the TRAC guide
    (below), this case turns 11 highest-CFD blocks from NA to created and changes nothing else
    in them: README guide, per-sample, 2 alternative alignments
    (chr11:35248792 (+), CFD 0); population-level none; TRAC guide 2 rows (chr17:77419671 (−),
    CFD 0.008, and chr2:159346 (−), 0.003) and 7 alternative alignments (chr1:246083493 (+),
    chr20:63226848 (+), chr4:183404212 (−) three, chr5:157864188 (+) two), CFD at most 0.008; 5
    of them (the insertions at chr17, chr2 and chr4) 2.8.1 also read created. Its reach beyond
    those 11 depends on the guide and the panel, and it is largest beside hg38_mega, a
    sites-only panel whose five sources hold many insertions in short tandem repeats. Of every
    indel block of these runs judged without this case and with it (the code of each run of
    2.10.0 gives back every value of its tables), it turns NA to created, and changes nothing
    else:
    - chr22, the README guide with NRR at 4 mismatches + 1 DNA + 1 RNA bulge, per-sample on
      HGDP + 1000 Genomes beside hg38_mega (a gate configuration): 260 blocks of each kind
      (highest CFD, fewest mismatches and bulges, highest CRISPR-Bulge) in 646 of its 762,646
      alternative alignments; the highest-CFD ones at CFD at most 0.057, 19 above 0.008; 12
      insertions, 234 of those 260 at three in (TA)n repeats (chr22:18201792 T>TATATCA,
      18201794 A>ATATATTG, 24238776 T>TAAGATAG; chr22:18201791 (−), its PAM TGA wholly inserted
      beside the reference's AAA, CFD 0.057). The same configuration population-level: none.
    - chr22, the checker's three repeat-rich guides with NRG, per-sample on HGDP + 1000 Genomes:
      4 alternative alignments (chr22:45890423 (+), its PAM CGG wholly inserted beside the
      reference's AGG, CFD 0.115; 45890407 (+), 0.040; 36821519 (+) and 34025930 (−), CFD 0);
      population-level none.
    - Genome-wide, hg38_mega alone, five guides (README, `ACTGAAATCTGTAAGCAGGC`, TRAC, EMX1,
      VEGFA site 3) with NRG at 4 mismatches and no bulge, population-level: one block in each
      of 8 rows on mega's published index (one
      highest-CFD block, chr14:91881120 (−), VEGFA site 3, its PAM GGG wholly inserted beside
      the reference's TAG, CFD 0.113; one fewest-mismatches block, chr7:1446227 (+), 0.036; six
      highest-CRISPR-Bulge blocks), in 7 of them on a rebuilt mega.
    - Genome-wide, HPRC: the rows of the one genome-wide HPRC table there is (CRISPRme 2.5.4,
      per-sample, `TGCTTGGTCGGCACTGATAG` with NRG at 4 mismatches + 1 + 1, placed as 2.10.0
      places them; 63% of its rows and 86% of its alternative alignments hold the variants they
      list; its own PAM_creation rule is not one this can check): 17 highest-CFD blocks (3 rows,
      14 alternative alignments), CFD at most 0.011.
    - None in the other chr22 gate runs: HPRC and its unphased copy (both modes), and the README
      guide (NRG, both modes; NRR), TRAC and SaCas9 (2/0/0, 4/1/1) on HGDP + 1000 Genomes.
    The genome-wide mega tables of CRISPRme 2.8.1 (a pre-release, NRR and NRG, 4 mismatches and
    1 DNA + 1 RNA bulge) cannot be judged so: 76% and 82% of their indel rows hold SNP alleles
    they do not list. In the SNP+indel oracle T2 and QW, and in `test_indel_row_coordinates`
    DUPS and W2, now read created;
    `test_indel_snp_cis.test_pam_reference_place_an_additional_inserted_pam_is_created` pins
    both strands, 3′ and 5′ PAMs, a complex record's added bases, and the cases the
    additional-PAM case leaves as they were.
  - chr22, released 2.8.1 image against 2.10.0's post-analysis on it (CRISPRitz 2.9.1, index format
    1): README guide NRG per-sample 2 alignments, 21052639 (−) (TGG → NA; above, now one of the
    alternative alignments of 21052638's site) and the row of 21056178 (−) (NA → AGG);
    population-level the row of 21056178 (−); NRR per-sample 4, 21052639 (TGG → NA) and the three
    alignments of 44115947 (+), now the row of 44115944 and alternative alignments at 44115944 and
    44115946 (NA → TAA). TRAC guide, per-sample: the row of 28013783 (+), wholly inside an insertion
    (NA → CAG), and at 50193928 (−) the alternative alignments of three 48-base alleles that differ
    from the reference's unit there, so that no placement moves them off the PAM (NA → GAG). The two
    96-base alleles there hold the alignment twice, and 2.8.1 listed each copy (NA at 50193950, GAG
    at 50193998); each allele is now one alternative alignment at the anchor, GAG: one allele's
    copies are both created, and the other's left copy, which a placement further right puts on the
    reference's own PAM, is not, but its right copy is, and the row of two copies is created when
    either is. The row of 50193928 (−) and its alternative alignment of the 48-base allele that
    repeats the unit exactly keep NA, as 49196564 (−) does. In the SNP+indel oracle Z2 (wholly
    inserted) reads TGG, Z4 NA and Z5 TGG (partly inserted), T, PR, PM, QN, QZ and the Cas12a
    profile's C6 and CB1 NA, and T2, QW (both additional PAMs), QC, QD, QA, QX, QY, QV and CB3
    created (below).
  - Genome-wide, 2.8.1's tables with each row's `PAM_creation` computed by 2.10.0's code
    (2.8.1's code gives back every value in them), highest-CFD alignments: README guide,
    per-sample, 99 go NA → created (70 rows and 29 alternative alignments): a PAM across a
    deletion's junction on the − strand 56 (CFD at most 0.083), a PAM holding inserted bases on
    a row that starts inside the insertion 27 and on a row that starts on a reference base 16;
    and 4 created → NA (3 rows and 1 alternative alignment); population-level 70 and 3 rows;
    TRAC guide, per-sample, 113 (67 and 46: deletions 29, CFD at most 0.039; rows inside an
    insertion 58; rows on a reference base 26) and none created → NA (without the additional-PAM
    case, 109 and 5). HGDP + 1000 Genomes holds no complex record.
  - HPRC's chr22 holds 8,022 complex records with a net insertion and 1,055 with a net
    deletion (against 106,118 insertions and 80,464 deletions). Every block of a row that names
    one reads as an independent re-derivation from the VCF record reads it (the README guide,
    per-sample, 12 blocks of rows and 1,299 of alternative alignments, population-level 12;
    the TRAC guide, per-sample, 111 and 4,299). With the TRAC guide three CFD-0 alignments
    wholly inside the added bases of three complex records are not created (9 blocks): the row
    of chr22:37509610 (−) and alternative alignments at 42134819 (−) and 42135364 (−), whose
    added bases repeat the reference after them, so that placed further right their PAM is
    the reference's own GGG.
- The SNP+indel oracle (`test/indel_snp_oracle`) checks every indel row's start (strictly: at an
  occurrence on a listed carrier's haplotype that holds the row's variants; up to now a row with
  no carrier occurrence within 40 bp of its start was not checked), `Variant_info_spacer+PAM`
  and `PAM_creation` against its carriers' haplotypes, plants Z, Z2, Z3 (rows starting inside an
  insertion), Z4 and Z5 (a PAM partly inserted, the reference PAM beside the protospacer valid
  and not), X (an insertion holding two targets: both are listed), X2 (one holding a target
  twice: one row), T and T2 (an insertion after a reference protospacer that copies the
  reference's own PAM, not created, or adds one before another reference PAM, created as an
  additional PAM),
  PR, PM, QC, QN, QD, QW and QA (PAMs judged wherever in its repeat the VCF writes the indel:
  tandem duplications of a unit holding a target, an insertion that holds the protospacer's end
  in both its places, a non-repeat insertion on a row starting on its anchor, a deletion across
  a − strand PAM, a wholly inserted PAM beside a reference protospacer holding a valid PAM, an
  insertion of the protospacer's end and the PAM), QX, QY, QZ and QV (complex records: A>T and
  C>T with a whole target in their added bases, G>CCA on a row starting on the replaced base,
  TG>C across a − strand PAM), and has a Cas12a profile (5′ PAM TTTV, both strands, rows
  starting inside an insertion, PAMs wholly and partly inserted, a tandem duplication of a PAM
  (C6), a SNP past a deletion, and CB1 and CB3, the placement rule on each strand); its
  `PAM_creation` expectation builds every placement of the row's indel on the haplotype the
  row's variants make. The released v2.8.1 image fails the oracle 239 times (SpCas9) and 60
  times (Cas12a); 2.10.0 passes both, and the rule without its additional-PAM case fails it 8
  times (SpCas9: T2 and QW, three blocks and the site's check each). Unit tests:
  `test_indel_variant_positions` (the real
  integrator), `test_indel_pam_creation`, `test_indel_row_coordinates` (rows starting inside an
  insertion, rows whose PAM an insertion adds after a reference protospacer, PAMs judged
  wherever in its repeat the VCF writes the indel, complex records, 3′ and 5′ PAMs, both
  strands), `test_indel_snp_cis` (the placement rule against every placement built whole, on
  3,000 random rows and on 3,000 more, over 1,000 of them complex records, and the same answer
  for every record that writes one haplotype) and `test_representative_tiebreak` (the real
  merge: alignments that start inside one insertion, and two copies of one target, created when
  either copy is, in either order).
- **The release gate `scripts/check_alt_pam.py` lets an indel row's REF text hold an N where
  the reference genome does** (the gate's no-N check, since 2.8.1).
  - An indel row's REF text is the reference at the row's coordinates, as many bases as its
    target holds, and next to an assembly gap it can run into the gap while the target, on
    the haplotype carrying the indel, holds none. On HPRC's chr22 the README guide's rows at
    chr22:11978143 (−) and 11980225 (+) (3 blocks each) fail 2.8.1's gate, and 15 such
    targets of the released 2.8.1 image's table do.
  - Such an N now passes where the genome itself holds an N at that position, read from the
    row's start and strand and the text's gaps (the genome given with `--genome`, else the
    run's own: `Genomes/<Genome_ref>` beside its `Results` folder); an indel row is an
    ALT-origin block whose `Variant_info_genome` names an indel. Every other N fails as
    before: an ALT text's, a REF-origin block's REF text (the reported target itself), a SNP
    or MNV row's REF text, an N over a reference base, and one the gate cannot check against
    a genome. HPRC chr22, README guide, per-sample: those 6 targets pass and nothing else
    changes (on the released image's table, its 15); the chr22 searches of HGDP + 1000
    Genomes, the self-test and the SNP+indel oracle hold no N. Covered by
    `test_check_alt_pam`.
- **A carrier resolved PUTATIVE is listed only on the alignment it was resolved on** (2.8.1;
  indel and MNV rows, both modes).
  - A carrier whose genotypes cannot put an allele on the indel's haplotype (an unphased call,
    a missing allele, and every carrier of an MNV) gets the strongest target its own alleles
    allow on each alignment: the guide's base at a position the alignment pairs with a guide
    base, the base with the higher CFD at one it leaves as a DNA bulge (the reference base where
    no CFD is scored: a 5′ PAM, or a guide or PAM not 20 and 3 nt long). So two alignments of
    one target string can list it with different bases. The merge keyed an indel or MNV row by
    its cluster position, variants and upper-cased target, not by its aligned spacer: the two
    alignments' rows were one entry, the first in the file's order, with the carriers of both.
    Such a carrier could then be listed on an alignment where its own alleles give a stronger
    target, and the alignment it was resolved on left both tables. SNP+indel oracle, site U (S19
    0/1 for a deletion and for the SNP whose alt the guide needs): the target
    AC-TGA?ATCTGTAAGCAGGCTGG aligned as A-CTGAAATCTG… gives S19 the guide's A (CFD 0.93), and
    aligned as ACTGAA-ATCTG…, where that base is a DNA bulge, C (CFD 0.014; 0 with A); S19 was
    listed with C on the first, CFD 0.423, the row of S20, who has C (an alternative alignment,
    in the highest-CFD block; in the CRISPR-Bulge block S19 was listed so at 7999 too).
  - The merge now keys such a row by its aligned spacer too. Rows of one alignment still merge
    (one target from two VCF datasets, or two copies of one target inside an insertion), and
    the alignments of a site that name the same variants with the same carriers are still one
    entry, the best by the order that picks each block's representative (METHODS, "SNP+indel
    off-targets: each carrier's own haplotype"). A phased carrier has a target string on every
    alignment of it, so only alignments of one target string that list different carriers,
    through a PUTATIVE one, now keep an entry each. At site U, S19 is listed under the deletion
    alone only on alignments where the SNP's base is a DNA bulge, and A-CTGAAATCTG…, with C
    facing the guide's A, lists S20 alone. Carrier sets are compared whole, so that every block
    keeps one row count whatever its order; so an alignment whose carriers are all listed on a
    better alignment of that target and variants still keeps an entry when the better one also
    lists a PUTATIVE carrier resolved to another base on the weaker one: with a SNP whose base
    the weaker alignment leaves as a DNA bulge, only the carriers homozygous for the SNP, or
    phased with it in cis, are listed on the weaker one with the SNP. That entry is an extra
    alternative alignment, its carriers and score right (none in the searches below, nor on
    chr22 of HPRC and its unphased copy).
  - Cost: the merge sorts and folds one row per alignment where it sorted one per target
    string, and still reads each target's place on the haplotype once, whatever its alignments.
    With the README guide on HPRC's chr22, per-sample, each of its three merges takes 4.4 to
    4.6 s against 2.8.1's 3.1 to 3.5 s (the cost note of the first entry above).
  - chr22 of HGDP + 1000 Genomes, the searches above (README guide NRG per-sample and
    population-level, NRR per-sample, TRAC guide per-sample): every table is byte-identical
    with and without this fix. Of their groups of indel or MNV rows with one cluster position,
    variant list and target string, 105 of 233 (NRG, both modes), 259 of 629 (NRR) and 131 of
    300 (TRAC) hold two or more alignments, each group with one carrier set, and each still
    kept as before. On chr22 of HPRC and of a copy of it with every fourth sample unphased (the
    real-data indel check's builds; README guide per-sample and population-level, TRAC guide
    per-sample), every table is byte-identical too. The real-data indel check
    (`scripts/check_indel_rows.py`, Added), which found the defect, found no carrier listed so on
    chr22 of HGDP + 1000 Genomes, HPRC or an unphased copy of HPRC.
  - Covered by `test_representative_tiebreak` (site U's rows through the real merge; without
    this fix S19 is on the CFD-0.423 alignment, or that alignment is gone; and an alignment
    whose carriers are a part of a better one's keeping its entry in every order) and by the
    SNP+indel oracle. It checks again every carrier an indel row lists (a phased one at an
    occurrence of the target holding every variant the row names, an unphased one carrying every
    allele it names) and that every variant it names is a record of the VCF, which the stricter
    start check above had stopped doing, and now also that an unphased carrier's target is the
    strongest its own alleles allow on the row's alignment. Without this fix that check fails
    twice, at site U.
- **`build-index-only` of a sites-only dataset says on stdout what builds its registry, where
  it warned on stderr to run it again with `--samplesID`.** A sites-only dataset has no
  genotypes: its registry and indel frequencies come from its INFO AF fields. The build of the
  mega printed the 765-byte `WARNING: INCOMPLETE VARIANT INDEX` banner on stderr (which fails a
  CRISPRme stage that reads it), told the user to re-run with `--samplesID`, which no sites-only
  dataset has, and, from the presence-genotype copy of its VCF, built a phased indel store that
  named the pseudo-sample `MEGA` as every indel's carrier. A dataset whose VCFs have no sample
  columns, or whose one sample is `synth_sites_gt.py`'s presence genotype (its new
  `##CRISPRme_sites_only=` header line), now gets a `NOTE [build-index-only]` on stdout naming
  `build_mega_registry.py`, `build_mega_indel_af.py` and `mega_rebuild.sh` (and, for a VCF
  without samples, that its indels need the presence genotype), and no phased indel store; a
  genotyped dataset without `--samplesID` is warned as before. A build for another PAM on a
  finished sites-only install, the recipe's route to another PAM, found the registry in place
  and said to run it again with `--samplesID` to rebuild it; it now says
  that the registry and the indel frequencies in place are kept and come from the VCFs' INFO AF
  fields (on the rebuilt mega's chr22, the NRR index built so: stderr empty). Covered by
  `PostProcess/test_mega_rebuild.py`.
- **Every command CRISPRme prints, and every block of the docs that removes or moves a part of a
  dataset, does the same pasted into bash or into zsh, the default shell of macOS.** An interactive
  zsh expands a pattern on the command line itself and stops the whole command where one matches
  nothing (`no matches found`), where bash passes it on as it is, and reads a pasted `#` as a word,
  not a comment. The removal of the hidden folders a build leaves after a container stop
  (`docs/TROUBLESHOOTING.md` §10, `docs/DOCKER_QUICKSTART.md`), one `rm -rf` of three patterns,
  removed none in zsh where one matched nothing; it is a `find` of each pattern now. The commands
  new in this release do the same in either shell: a search's note of windows too short on a
  sites-only dataset gives the removal of the dataset's indexes as a `find` of each name pattern
  (`indel_window.index_removals`), and §12's commands are handed to bash whatever shell they are
  pasted into (`bash -euo pipefail -s "$DATA" "$NEW" "$SRC" "$REPO" <<'EOF'`, the recipe reading
  none of them as its input). Every other command the messages give (the refusals,
  `build-index-only`'s warnings, the download's notes, the indel search's rebuild and download)
  quotes each path and is the same in either shell. The tests paste each into an interactive bash
  and an interactive zsh with their default options (`test_indel_window`'s `pasted`), with no index
  of the dataset, an index of each kind, or one kind alone: the note's removal, §12's commands with
  the stub engine (a zsh twin of `test_mega_rebuild`'s class) and with a stub of the recipe that
  reads its whole input (`test_indel_window`, which runs in macOS's own bash 3.2 and zsh too),
  §10's, and the removals of the refusals, warnings and notes, on a copy of the fixture in zsh and
  in place in bash, the two left the same; a chain that builds or downloads runs with stubs that
  record each program's arguments, the same in either shell. The `unit-tests` job installs zsh (the
  light image and GitHub's runner have none) and the release gate's step 1 does too; an HPC node's
  unprivileged sandbox, which can install none, allows the skip `zsh is not installed`
  (`docs/RELEASE_CHECKLIST.md`).

### Security

- **The web app follows no link another user put in its data folder.** A member of the data
  folder's group can write `Results/`, `Settings/` and the job folders in them under a umask of
  002, and the web app listens on every network interface. It followed a link put there: the
  Settings FAILED banner and Show full log, a search's log panel and the results downloads
  (`GET /Results/<path>`, a link in a job folder, or `Results/<name>` a link to a folder of the
  user's) showed and served any file of the user's to anyone who could reach the web app, and a
  Settings job wrote its log through one, over a file of the user's elsewhere (2.8.1 too). The
  inventory of what the web app reads, serves and writes found more of the kind, each fixed
  too: the status page's banner, the History table, the index labels and PAM files of the
  Settings page and the search form, the VCF headers, sample lists and markers, the results
  pages' tables, images, database and archives, and the email notification's files; the
  chunked upload (the browser's data went into a `.part` a link named), the annotation upload
  (into `<name>.uploading`), the email settings (the password into `.email.json.tmp`, or into
  that file when another user made it first), the annotation manifest and active annotation,
  the sample lists (through a temporary name the process id and thread made), the PAM files,
  the tables' filter (`.dropdown.json`), the mode file, the job's files a search writes at
  Submit, the logs of a search (the shell's `1>` and `2>`), the plots, zips and tables the
  results pages write (`zip`, `grep >`, `to_csv`), the COSMIC record and the
  concurrent-searches setting, and the download progress a Settings job writes; and the cache
  of the results tables, pickles Flask-Caching loads, kept in `Cache/` of the data folder,
  where another user's pickle ran as the web app's user when it was loaded. Three more of the
  kind: the personal-assembly results page read the two haplotypes' folders the combined
  job's `.Params.txt` names (which another user can write, in a combined job folder they can
  make) through a link put in `Results/` under that name, a `..` or a path, and
  showed the results of any search of the user's on the page and in its Custom Ranking
  tables; a folder the web app made for files of its own in a folder others can write, and
  then used by its name, could be renamed away and a link to a folder of the user's put in
  its place, so that the Personal Risk Card's plots moved every file of that folder into the
  job's `imgs/`, which the download route served, an uploaded genome or personal-assembly
  bundle was unpacked into it (a bundle's `.ssh/authorized_keys` into the user's home), and
  the sorting of an annotation wrote over files there; and the concurrent searches setting,
  read with `open()` and written back whole, readable by all, copied a JSON file of the
  user's that a link at its name named into the data folder.

  Each such file now goes through `PostProcess/safe_files.py`: every folder below the data
  folder is opened in turn with `O_NOFOLLOW` (`openat`), so no link is followed at any step;
  a file read must be a regular file with no other name (`fstat`: not a link, a FIFO, a device
  or, in a folder others can write, a hard link); a file written whole is made under a name of
  its own (`O_CREAT|O_EXCL|O_NOFOLLOW`) and renamed over its name, so a link there is replaced,
  not written through, and a log is opened with `O_NOFOLLOW` and truncated only once it is
  known to be a regular file; a folder is removed within the folder that holds it
  (`shutil.rmtree(dir_fd=)`), and an upload is moved only if it is a regular file. The
  download route refuses a link at any step of its path (403), and an empty, `.` or `..` step
  (404). A folder one of its files names (the assembly page's haplotype folders) must be a
  folder of `Results/` named alone, and is read as the others are. A program the pages run on
  a job's files (the region page's `grep` and `awk`, the plots, the radar chart) reads copies
  of them or its standard input, with no shell, and writes in a folder of the web app's own
  whose files are then renamed into the job's folder; the archives are made in Python. A
  folder the web app makes for files of its own in a folder others can write (those
  programs' outputs, an upload unpacked, an annotation sorted) is made under a name no one
  could make first, mode 0700, checked to be that very folder, and then used through its
  descriptor alone (`/proc/self/fd/<n>`), never by its name again. A Settings job's folder
  is writable by the web app's user alone, and the tables' cache is in a folder of the
  server's own in the temporary folder (`tempfile.mkdtemp`, removed at exit; in memory when
  that folder is writable by others and not sticky). A link is followed only where no one
  else can have put it: a link of the user's (or of the data folder's owner, or root) in a
  folder only they can write, or a sticky one of theirs, such as a genome linked to a shared
  copy, a VCF dataset registered from a server folder, or `Results/` or `Settings/` linked
  onto a volume; in a folder the group can write the web app refuses those too, and below
  `Results/` and `Settings/` it follows none.

  Tests: `test_safe_files` (the unit-test job: each kind of file, link, FIFO and hard link, at
  each step, and the web app's own folders, renamed with a link put in their place),
  `test_web_no_links` (web-e2e's image step: the six cases of the live check, and each case the
  inventory and the fix's review added, through the real Dash server's Flask
  test client and the real functions that write, each refused and a legitimate file still
  read or served), and `test_settings_progress` (the Settings page's readers and writers,
  without Dash). Each fails on the code before. `docs/TROUBLESHOOTING.md` §7 says what this
  protects and what a shared server still needs: the search and the commands the web app
  starts still write through links in folders others can write, and the web app has no
  login.

- **A search loads no Python module from the folder it is run from.** Every `complete-search`
  (`complete-test`'s too) runs the CRISPR-Bulge scorer's health check before it searches, as
  `python -c`, which puts the working directory first on Python's path: run from a data folder
  its group can write (a umask of 002 leaves it so), a module another member of the group put
  there (a `json.py`) ran as the user. The health check, the scorer's self-test (which
  `scorer-env check` runs), the look-up of the scorer env's python and the search script's
  pre-build of the annotation's index now run Python isolated (`-I`), and so do the developer
  benchmarks; the AoU retrieval script (`paper/`) checks its packages the way its steps import
  them. And `--debug` keeps the `PostProcess/` beside the `crisprme.py` that runs: it took the
  working directory's whenever there was one, and loaded the `memory_check.py` there at
  start-up, whatever the subcommand.
- **The web app's Settings Retry runs no command read back from a file.** Retry re-ran a failed
  job with the shell command its folder's `Settings/<job>/cmd.json` held, through a shell: a
  member of the data folder's group could write that file, and Retry ran their command as the
  web app's user. A job is an argument list now, run without a shell and kept in the server's
  memory for its Retry; no `cmd.json` is written or read. A job the server did not launch since
  it last started is started again from its card. A job's folder is made by the job, never one
  that was there before.
- **What a job reads back of its own files no longer reaches a shell as the shell's own text.**
  A sweep for the class found these, each read from a file or a folder another user could
  write: the guides of the guide file (`process_summaries.py`), the header of the indel
  search's part files (`pool_search_indels.py`), the names of the CFD graph files
  (`assemble_cfd_graphs.py`, which `post_analysis_only.sh` runs), and, on the results' region
  page, the guide (which the job's guide list vouched for) and the annotation of the job's
  annotated targets. Each is quoted, or its file removed without a shell, or (the region
  page's guide) checked to be letters: a line or a name put there runs nothing, and the files
  are those of before.
- **Three temporary names another user could make first are now the run's own.** A sweep of
  CRISPRme for code that loads, runs or writes through a file another user could put in place
  found these in released code:
  - The COSMIC-free copy of an annotation whose folder cannot hold it (a read-only or shared
    install) was written into `$CRISPRME_TMPDIR`, the working directory or `/tmp` under a fixed
    name (`.nocosmic.<annotation>`), by a strip writing beside it under one made of its process
    id: another user of a shared `/tmp` could make those names first, a link to a file of the
    user's among them, which the strip then overwrote with the annotation's lines. The copy is
    now made in a folder of the run's own there (`tempfile.mkdtemp`, 0700), removed with the
    annotation temp folders, and the strip never writes through a name that already stands
    (`O_EXCL`): where one does, in an `Annotations/` folder others can write, the copy is made
    in such a folder of the run's own instead.
  - The macOS app installer (`docs/install.sh`) wrote the launcher's AppleScript, which it then
    compiled into the app, under a name it made by adding `.applescript` to the file
    `mktemp -t` made: it writes it in a folder `mktemp -d` makes now.
  - `PostProcess/validate_indel_snp_coords.py`, a developer's check, wrote its overlaid genome
    under a name `tempfile.mktemp` gave: in a folder of its own now.

  A test (`test_no_code_from_files`, in the unit-test job and web-e2e's image step) keeps out
  what a scan of the source can show of the class: over every module but the tests, no pickle,
  marshal, shelve or the like (their loads run what a file names), no `eval` or `exec`, no YAML
  load but `safe_load`, no `tempfile.mktemp`, no `python -c`, `-m` or `-` that is not isolated;
  in the shell scripts, no `eval`, no `mktemp -u`, no name added to the one `mktemp` made, no
  `python -c`, `-m` or `-` that is not isolated. It also runs `process_summaries.py` and
  `assemble_cfd_graphs.py` on a planted line or name and, in the image's step,
  `crisprme.py --debug` from a folder holding a planted `PostProcess/`. The other fixes have
  tests of their own: `test_scorer_env` (the scorer's health check, its self-test and the
  look-up of its env's python), `test_settings_progress` (the Retry),
  `test_indel_empty_chromosome` (the indel targets' header) and `test_web_shell_safety` (the
  region page). A folder others can write still lets them do more than change a search's
  inputs and results: stop it, swap a folder it made there (the pieces' folder among them),
  put links it writes through (the web app follows none: above), and change what older
  parts of the pipeline pass to a shell. On a shared machine, keep the data, output and
  temporary folders writable by you alone (`docs/TROUBLESHOOTING.md` §7).

## [2.8.1] - 2026-11-05

### Added
- **`--prune-pam`: one index can serve many PAMs.** A *PAM-less* index stores the raw genomic flank
  instead of a matched PAM, and `--prune-pam` applies the PAM you pass during the search, discarding
  a leaf whose stored flank cannot match it. One index therefore answers any 3′ PAM no longer than
  its flank, instead of one index per PAM. Verified genome-wide over HGDP + 1000 Genomes (4,091
  samples, NRG, 4 mismatches + 1 DNA + 1 RNA bulge, per-sample): a 3-nt-flank PAM-less index, an
  8-nt-flank PAM-less index, and a dedicated NRG index produce **byte-identical**
  reports: identical integrated results, 182,369 rows each (the dedicated arm ran on a fresh install
  without the COSMIC licence, and matches once that empty column is set aside), and for NRR 386,012
  rows each, over a dedicated index, both PAM-less indexes, and the 3-nt one searched without
  `--prune-pam`. That was measured for one guide, which has no site at a contig's end: from a flank
  wider than the PAM the build does not index a PAM at a contig's very end or start (on hg38, 549
  NRG and 246 NGG sites, none on a primary chromosome; see Changed). Pruning changes only which
  leaves are written out, never how a guide is aligned, so it cannot move an alignment or a score.
  The cost is size, since nothing is excluded at build time: 110 GB against 28 GB for the HGDP +
  1000 Genomes variant index. Requires `--index-path`, and is command-line only — the web interface
  never passes the flag. The published PAM-less indexes store the flank on the 3′ side of the guide
  and serve no 5′ PAM, so a Cas12a (`TTTV`) search needs a dedicated index. A shorter PAM off a
  wider flank is served for a 3′ PAM only; a 5′ PAM needs an index built from a 5′ all-`N` PAM file
  at exactly its width, which its `.pam_build` records (an all-`N` index without one is taken for a
  3′ build at the published widths, 3 and 8: see Fixed), and the engine refuses any other width
  pairing rather than mis-parsing the index. The `NNN_3` indexes are published alongside the
  dedicated ones; a flank wider than 3 nt is not readable by earlier releases, so those live in a
  separate repository. Needs a CRISPRitz build that supports `--prune-pam`. See [`METHODS.md`
  §9](METHODS.md#9-pam-less-indexes-and-dynamic-pam-filtering).
- **A second dataset repo for wide-flank PAM-less indexes.** A PAM-less index with a 3-nt flank
  stores a 3-nt PAM region, as a dedicated 3-nt PAM index does, so any release can read it and
  `NNN_3` stays in `lucapinello/crisprme-data` (though a 2.8.0 search of the rebuilt `NNN_3`
  archives can fail or report malformed rows: see Fixed). A wider flank cannot be read by a
  release predating `--prune-pam`, so those are published to
  `lucapinello/crisprme-data-general-index`, which older defaults never point at. `download` and
  `publish-index` route on the flank width parsed from the index name — not on a
  list of names, so it cannot be forgotten at publish time — `download` falls back to the default
  repo when the routed one lacks the archive (and, if both lack it, says it looked in both), and the
  catalog listing merges both repos, taking each name's row from the copy `download` would fetch, so
  what is offered is what can be fetched. If the default repo cannot be read the catalog is empty,
  as before, rather than offering only the slower wide-flank indexes. Dedicated-PAM and `NNN_3`
  indexes are listed and downloaded from the default repo exactly as in 2.8.0, never looked up in
  the new one. `--hf-repo` / `CRISPRME_HF_REPO` still override. `download` takes
  an index's genotype companion and reference index from that index's own repo, so the new repo
  carries its own copy of `genotypes_hg38_HGDP1kGP.tar.gz`, byte-identical to the main repo's.
- **`indexes/SHA256SUMS` in both dataset repos**, written by `scripts/hf_sha256sums.py` from the
  checksums the Hub already records (a Git LFS object is addressed by its SHA-256; the oids match
  the independently computed `build-inputs/*.SHA256SUMS`), so, inside `indexes/`,
  `sha256sum -c --ignore-missing SHA256SUMS` verifies a download without anyone re-hashing 400 GB
  (`--ignore-missing` skips the archives you did not download; without it, a one-archive download
  reports every other archive as `FAILED open or read` and exits 1). `--staged` folds in the
  checksums of archives about to be uploaded; regenerating after the upload and diffing proves the
  Hub holds exactly what was staged. It refuses to write an empty file, which would verify nothing
  and read as a pass.

- **Unrecognized `complete-search` flags are now rejected.** `complete-search` parses `sys.argv` by
  hand, so a flag nothing reads was simply ignored: `--prune-pams` instead of `--prune-pam` ran a
  genome-wide search with pruning quietly off, finished without complaint, and was detectable only by
  diffing the results against a dedicated index. Unknown flags now fail up front, with a suggestion
  for a near miss.
- **Settings: configurable number of concurrent search jobs.** The web app ran at most 2 searches at
  once (a hard-coded legacy limit); this is now adjustable from the Settings page (or the
  `CRISPRME_MAX_CONCURRENT_JOBS` environment variable), clamped to `[1, 16]`. The **default stays a
  conservative 2** — each genome-wide search is memory-heavy (~tens of GB of RAM) — so a laptop / the
  public server is never accidentally oversubscribed; raise it only on a machine with enough RAM and
  cores. Extra jobs beyond the limit simply queue. Applies on the next app restart. When
  `CRISPRME_MAX_CONCURRENT_JOBS` is set it takes precedence: the Settings card says so and its input
  is disabled, and a value that is not a whole number from 1 to 16 is ignored or clamped, with a
  one-line warning at startup.
- **Settings: Hugging Face download progress bar.** Index/annotation downloads now show percent,
  size, ETA, and phase in the Settings page, backed by an env-gated progress file
  (`CRISPRME_PROGRESS_FILE`); the progress path is a no-op when the variable is unset, so the CLI
  happy path is byte-for-byte unchanged.

### Changed
- **CRISPRitz pin moved to v2.9.1**, the tag carrying `--prune-pam` plus eight engine fixes: a
  genomic `N` in a stored PAM/flank region no longer drops the target; a non-`.bin` sidecar in the
  index directory no longer crashes the search; a PAM/flank width mismatch is refused up front
  instead of mis-parsing the leaf stream, and `buildTST`/`searchTST`/`searchBruteForce` now have
  their exit status checked, so a crashed search can no longer be reported as an empty result; a
  multiallelic site no longer compounds its indel alleles into one fake contig; the compiled C++
  `enricher` no longer drops a SNP wherever an indel shares its position; `enricher.py` keeps the
  real SNP at a multiallelic site whose ALTs include `*` (it left the base unchanged; the C++ port
  already coded it); and `add-variants` now fails when an enricher fails, instead of exiting 0 with
  that chromosome's enriched genome missing, which the index build would then have indexed as it
  stood (the Python enricher, moreover, no longer needs a `python` on PATH, and no longer races
  its sibling workers to create their shared output folder, which could lose a chromosome); and
  `buildTST` skips a contig too short to hold one target, such as the header-only FASTA the
  enricher writes for a chromosome with no indel, instead of crashing on it.
  Applies to the Docker build (`crispritz_ref`) and `install_from_source.sh`
  (`CRISPRITZ_REF`). The `*` case needs a multiallelic VCF, and every CRISPRme-supplied VCF is
  split, so it moves no published index.
  **No published index is affected** by the C++ enricher fix: the image built only the three search
  binaries, so enrichment ran through `enricher.py`, confirmed by direct measurement on the
  artifacts (chr22:10684299 carries a SNP and an indel as separate records; every enriched
  `chr22.enriched.fa` on the build host holds the IUPAC `M` there, not a plain `C`). A **source**
  install is the exception -- `install_from_source.sh` has installed the compiled binary for some
  time, so an enriched genome produced that way before CRISPRitz 2.9.1 is missing the SNP at every
  position that also carries an indel, and should be re-enriched.
- **The compiled `enricher` is now installed in the image, making it the default enrichment path.**
  It is built beside the three search binaries and copied to both places `crispritz.py`'s
  `_enricher_command()` checks, matching what `install_from_source.sh` already did and removing a
  silent divergence between the two install routes. Measured **1.82x** faster than `enricher.py`
  through the real `add-variants` CLI on the FULL chr22 of HGDP + 1000 Genomes -- 1,998,332 records,
  4,091 samples, 2.7 GB of output: 1,776 s vs 974 s -- on the stage that dominates a from-scratch
  genome-wide build. Gated on CRISPRitz 2.9.1's byte-identity fixes, verified at that same scale:
  all four enricher outputs match `enricher.py` hash for hash, as do the 17 synthetic cases of
  `verify_enricher.sh`, the SNP+indel combinations among them. The same holds off Linux/amd64:
  natively on macOS arm64 (Apple clang, libc++) the compiled port reproduces those full-chr22
  hashes exactly, and so does `enricher.py` under pandas 3 (the recipe leaves pandas unpinned);
  inside the arm64 image, the binary it ships reproduces them too.
- **When a dedicated index for the PAM is installed beside a PAM-less one, the dedicated index is
  now searched.** The index scans settle every choice by rule: the requested PAM first, then an
  index built for this very guide length, then the smallest sufficient bulge budget, then the
  narrowest PAM-less flank. 2.8.0 kept the smallest budget first, so with `NRG_4` and `NNN_3`
  installed it searched `NNN_3`; 2.8.1 searches `NRG_4`,
  which gives the same report faster (genome-wide, the search stage took 44-51 min on a dedicated
  NRG index against 2 h 59 min on `NNN_3` under `--prune-pam`). No rule depends on glob order, so
  the choice cannot depend on the shell's locale either, which matters now that PAM-less indexes
  of two widths can sit side by side: `NNNNNNNN_3_hg38` globs before `NNN_3_hg38` under
  `LC_ALL=C` and after it under `en_US.UTF-8`. `PostProcess/test_index_resolution.py` checks each
  rule with the wrong candidate globbing first, and runs the whole shipped script against a stub
  engine to check that each scan hands the search the index it picked.

- **`build-index-only` makes a missing `--samplesID` impossible to miss.** Building a genotyped
  variant index without `--samplesID` (or with no usable entries) skips the dict-less Tier-0
  registry, so the index lacks fast post-analysis, the report's variant-count panel and the web's
  data-type labels, and cannot be published. The one-line notice is now a red banner on stderr
  that names the consequence and the fix (re-run with `--samplesID`). Behaviour is unchanged.

- **Install docs: Bioconda and macOS.** The README and website said Bioconda installs the old 2.1.x
  line; it has served CRISPRme+ (Python 3.11, Linux) since 2.7.9. The channel setup now uses
  `conda config` (Mamba 2 rejects `mamba config --add`), and the install names its version
  (`crisprme=2.8.1 python=3.11`), since an unpinned solve can silently fall back to a years-old
  release; `scorer-env create` and `doctor` are part of it. macOS is Docker-only: Bioconda has no
  macOS CRISPRitz, and the source build needs GCC (`buildTST` uses GCC's parallel-mode STL).

- **Docs and help text now match what ships and what is on Hugging Face.** The raw source VCFs are
  hosted (`vcfs/hg38_HGDP1kGP`, `vcfs/hg38_HPRC`, `vcfs/hg38_mega`, fetched with
  `download --what vcf --dataset <name>`), although the README's `download` reference, six pages
  under `docs/` and the error `--what vcf` gives for a missing dataset said they were not.
  METHODS, the HGDP + 1000 Genomes methods page and the troubleshooting page described
  population-level as the default analysis; they now describe the context-aware default the code
  has applied since 2.8.0 (per-sample on a phased genotyped index such as the default one,
  population-level otherwise), so on the default index it is `--population-level`, not leaving out
  `--per-sample`, that gives the lighter screen. The index tables now name the NGG, NRR and
  8-nt-flank PAM-less archives with their download sizes, all in GB (10⁹ bytes), and
  `docs/INDEX_PROVENANCE.md` records both dataset repos as they stand after the 2026-10-30 upload
  (the four replacements, `indexes/SHA256SUMS`). Help and warning texts that named unhosted
  datasets or stale values are corrected too: `build-index-only --help` now uses `hg38_HGDP1kGP`,
  `assembly-search --help` gives complete-search's `--max-total-edits` default as 6 (it said 4),
  and the warning for the retired `--fast` no longer says it used to force per-sample.
  The general-index card's search example now runs: it lacked `--index-path`, which `--prune-pam`
  requires, and `--samplesID`, and named a `--vcf` file `download` does not write. The website and
  the index pages say that a PAM-less index serves a shorter PAM only when it is a 3′ PAM (the
  card listed Cas12a's `TTTV`), and the README, the index pages, METHODS and the
  `complete-search --help` entry for `--prune-pam` that the published ones serve no 5′ PAM at any
  width (they said an equal-width one worked). README §1.1.2 checks an install with
  `crisprme.py --version` alone, and §3.1 shows the help with `crisprme.py --help`, since a bare
  `crisprme.py` exits 1 and creates the CRISPRme folders where it runs.
  `RESUME.md`, a scratch file committed by accident in 2.5.4, is gone from the tree, so the Docker
  image no longer ships it.

- **The web Settings page gives sizes in decimal GB, and `complete-search` prints its
  analysis-mode banner only for a variant search.** Settings divided by 1024 while printing GB, so
  every size it shows in GB now reads about 7% larger, as the docs and Hugging Face give it (GB =
  10⁹ bytes): `NNN_3_hg38` goes from 66.6 to 71.5 GB, and the 50 GiB upload limit now reads
  53.7 GB. A reference-only search printed the population-level banner, although it runs no
  variant analysis; it now prints none. The per-sample banner says whether `--per-sample` or the
  phased index's default chose it, and the population-level banner points at `METHODS.md` instead
  of a design note removed in 2.6.0. Search results are unchanged.

- **`--per-sample` on an index without the dict-less tiers now says what it reports.** An index
  built without `--samplesID` has only the classic per-sample dictionaries, and no
  `Dictionaries/registry_<vcf>/` or `genotypes_<vcf>/`. This covers the index that benchmark-mode
  `complete-test` builds, and a build from the web Settings page before this release (which now
  passes `--samplesID`: the entry on a search of a VCF dataset built there). On such an index,
  `complete-search --per-sample` still promised "CONFIRMED cis phasing, named carrier samples and
  exact joint AF", but wrote no phase-confirmation or SNP+SNP co-occurrence table. The banner now
  says that this dataset's results name the carrier samples, with the `AF` of the classic per-sample
  dictionaries (an indel's, of the index's indel log), which CRISPRitz `add-variants` copied from
  the VCF, but have no CONFIRMED/PUTATIVE cis phasing, no SNP+SNP co-occurrence and no exact joint
  AF. It also says to rebuild with `build-index-only --samplesID` or download a prebuilt index. The
  banner of an index with the tiers, and every result, are unchanged. Covered by
  `PostProcess/test_build_index_only_atomic.py`.
- **`complete-test` now says when it ignores `--vcf_dataset`.** The benchmark mode, which
  `--vcf_dataset` configures and `validate-test` checks, runs only with
  `CRISPRME_ALLOW_ONDEMAND_BUILD=1` set. A Docker user who put the variables in front of `docker
  run` set them on the host only, and `complete-test` silently ran the prebuilt-index smoke
  instead. It now prints one line on stdout saying so, and that in Docker the variable goes with
  `-e`. The run and its exit status are unchanged. Covered by `PostProcess/test_complete_test.py`.

- **A search of a VCF dataset built in the web Settings page reads its dict-less tiers, so its
  tables change.** A variant build in Settings now passes the dataset's sample list as `--samplesID`
  when its VCFs have samples (see Fixed), so it also writes the dict-less tiers
  (`Dictionaries/registry_<dataset>/` and `Dictionaries/genotypes_<dataset>/`). Searches of an index
  built (or built again) in Settings now read them, as searches of a command-line `--samplesID`
  build and of a downloaded index do, where they read the dataset's dictionaries before. On a phased
  dataset a search now runs per-sample by default, as on the default index (*Population-level* on
  the search form is the faster worst-possible screen), and a per-sample search names on each row
  only the samples one of whose haplotypes carries all of the row's variants (of two samples with
  the same two SNPs, one that carries both on one haplotype is named on the row of both SNPs, and
  one that carries one on each haplotype is not, where a population-level search names both).
  Measured on a phased 6-sample panel, with a population-level search of one index on its
  dictionaries and then on its tiers, the tables change as follows: a SNP's allele frequency is
  computed from the genotypes of the samples the list names, to six significant digits
  (`0.333333`), where the dictionaries gave the `AF` that `add-variants` copied from the VCF
  (`0.3333`), and an indel's is still the `AF` of the index's indel log; and `Other_motifs` counts
  the alignments the tiers give at a site: one fewer at a site where the dictionaries also listed
  the reference alignment as a variant one, for the carriers of a SNP that destroys its PAM. The row
  of an indel and a SNP that one haplotype carries is the same on both, with the same carriers,
  since this release's indel fix resolves it from the per-sample SNP dictionary too (the entry "An
  indel off-target near a SNP was reported with SNP alleles its carriers do not have" under Fixed).
  The result folder also holds the SNP + indel and SNP + SNP co-occurrence and phase-confirmation
  tables, and the shareable report gives the dataset's SNP and indel counts and its SNP + indel cis
  co-occurrences. A dataset built in Settings before this release has no tiers until its variant
  index is built again there, and its searches read its dictionaries until then; their SNP + indel
  rows change all the same, with that indel fix. Writing the tiers takes memory that a build without
  them did not need: at panel scale ~150-180 GB a chromosome, by default up to 4 chromosomes at once
  (~700 GB, `CRISPRME_TIER_WORKERS` sets how many). A build that runs out of it fails with a message
  that says what to do (see Fixed).
- **A genome uploaded in the web Settings page under the name of an installed genome replaces it,
  and is refused while indexes built on a genome of that name are installed.** The upload went into
  that genome's folder, beside the files already there (and so into the shared copy, when that
  folder is a link to one). It is now built in a hidden folder and replaces the installed genome
  only once whole; a link is replaced and the copy it points to left alone. It is refused, at its
  first chunk, while indexes or variant genomes built on a genome of that name are installed
  (`genome_library/<PAM>_<N>_<genome>[+<dataset>]`, `Genomes/<genome>+<dataset>`): every search
  and build of the new genome would go on using them, with the sequences and positions of the one
  they were built from. Remove them first (an index under *Remove installed data*, a
  `Genomes/<genome>+<dataset>` folder from your data folder), or upload the genome under another
  name; to add the very genome an installed index was built on, use *Download genome*, which this
  does not refuse.

- **The documented self-test now runs every benchmark, and it ends `6 passed, 0 failed, 0 skipped`.**
  **Affected:** anyone who runs `complete-test`'s benchmark mode and `validate-test`, as README
  §1.2, §1.3, §2.2.2, §2.2.3 and §3.2.1, `docs/DOCKER_QUICKSTART.md`, both commands' `--help`, the
  installer's last line and `validate-benchmarks.yml` give them. All of these set
  `CRISPRME_SKIP_HEAVY=1`, on the claim that the bulge-2 index builds need more than 16 GB of RAM,
  so each left out 2 of its 4 benchmarks. That claim was wrong: the run peaks at 3.66 GB of RAM,
  and it passes in a container held to 16 GiB, 4 CPUs and no swap. **What changes:** the commands
  no longer set it, and CI no longer does, so every benchmark runs, and CI fails if one did not.
  All six took about 25 minutes at 8 threads on an Apple Silicon Mac in testing, where the two
  light ones took about 12. **What to do:** nothing. The variable stays as an opt-out for a very
  small machine: `complete-test` says what it leaves out, and `validate-test` ends `2 passed, 0
  failed, 4 skipped`. A folder that ran the old command has no output for the others:
  `validate-test` there ends the same way, saying `complete-test targets not found`. Covered by
  `PostProcess/test_validate_test.py`, `PostProcess/test_complete_test.py` and
  `PostProcess/test_ci_workflows.py`.
- **Two new benchmarks that one lost site fails, `cas9_sg1617_n5` and `cas12a_hbg_n5`.** The two
  bulge-2 benchmarks could hardly catch a lost site: `cas12a_hbg_simple`'s brute-force reference is
  a header with no rows, so that case compares empty with empty, and `cas9_sg1617_simple`'s holds 3
  rows at 2 sites. The same guides at `--max-total-edits 5`, on the same indexes, have 381 and 92
  sites on chr22, and CRISPRme matches brute force on them, on CRISPRitz 2.9.1 and on the 2.9.0 CI
  overlays. No result was lost: this was a gap in the test's power. Their references are in
  `test/benchmark/max-edits-5/`, which Docker, source and Bioconda installs all hold, so they need no
  network. Covered by `PostProcess/test_validate_test.py`.
- **CI runs what it says it runs** (contributors). `unit-tests.yml`'s job limit goes from 10 to 20
  minutes: the hosted job took 523 s at the first release head of 2.8.1, and the steps have grown by
  a quarter since, which predicted about 640 s, past the limit (GitHub has since run it in 14 min
  50 s and 13 min 55 s on two release candidates). `web-e2e.yml` gets a step that runs, in the image, the tests that skip in the light
  job for want of BEDOPS, minimap2, impg or Dash: `test_assembly_annotate`, which no workflow named,
  the impg truth tests, the flag-gate behaviour tests, the `post_process.sh` test, whose own step in
  the light job tested nothing, `test_index_resolution`, and the web app's start-up and shell-safety
  tests (`test_app_settings`, `test_web_shell_safety`): 527 tests, about 100 s. It fails on any
  skip but the two the image cannot help. `validate-benchmarks.yml`'s smoke step runs the real
  Hugging Face download test, which no job ran. The path filters of `unit-tests` and `web-e2e` now
  start, on a change to any file one of their tests reads, a job that runs that test, as found by
  replaying each step with every file read logged: `unit-tests` lists every file its tests read,
  and `web-e2e` every file read by the tests only it runs (the docs and scripts its in-image step
  reads through `test_complete_search_flags`'s scans start `unit-tests`, which runs the same
  scans). Before, a pull request that changed only `pages/`, `scripts/`, `docs/`, the README,
  `test/benchmark/`, `test/data/`, `assets/`, or a script outside `PostProcess/` such as one in
  `seq_script/`, did not start `unit-tests`, and one that changed only `PostProcess/`,
  `seq_script/`, `PAMs/` or `download_hprc_assembly.py` did not start `web-e2e`. Covered by
  `PostProcess/test_ci_workflows.py`, which `unit-tests.yml` runs.
- **`docs/RELEASE_CHECKLIST.md` Gate B gives the local gate** (maintainers): the exact commands that
  leave nothing skipped, on the release image, amd64 and arm64, with the three skips it allows
  named. The six function-based test modules run as scripts there, since `python -m unittest` alone
  reports `Ran 0 tests` and `OK` for them.

- **`--prune-pam` from a flank wider than the PAM: what it cannot index is said, in the docs and
  by the search.** The README, METHODS section 9, docs/PRECOMPUTED_INDEXES.md,
  docs/DYNAMIC_PAM_INDEX_COMPAT.md, the general-index card in `docs/hf/` and `complete-search
  --help` said a PAM-less index with `--prune-pam` gives a report identical to a dedicated index.
  That was measured genome-wide for one guide, which has no site at a contig's end. The index
  build scans for a PAM only where a whole flank of K bases fits, so with K > L a + strand PAM with
  1 to K − L bases after it to the end of a contig, and a − strand PAM in the contig's first K − L
  bases, are not indexed, and a − strand PAM exactly K − L bases from the start is reported on
  the + strand at another position; K = L is unaffected. **Affected:** searches of the K = 8 index
  for a 3-nt PAM (on hg38, 145 + 101 NGG and 308 + 241 NRG sites, about 7.5 × 10⁻⁷ of all, none on
  a primary chromosome for those PAMs), new with K = 8 in 2.8.1. **What to do:** nothing for a
  guide whose sites lie on primary chromosomes; for one near the end of an alt, random or unplaced
  contig, use an index of the PAM's width or a dedicated one. The docs now say so with these
  counts, and a search that reads a flank wider than its PAM prints one `NOTE` on stdout, also
  written to the run's `Params.txt`. The engine is unchanged.
- **The limits every index has at contig ends and `N` runs are documented.** METHODS section 9
  and docs/PRECOMPUTED_INDEXES.md now say that an index of budget N cannot report a site whose
  guide lies within N − 1 nt of a contig start, a contig end or an `N` run, which a search
  without bulges reports from the FASTA (a variant search without bulges of a download reads the
  variant index, so its SNP variant rows have the limit too), so that an index of a larger budget
  is not a strict superset of a smaller one (for `NRG_3_hg38`, 1,050 NRG sites, 535 on primary
  contigs; the exposure that matters is a guide whose own on-target sits at such a boundary);
  that a − strand PAM at a contig's first base is reported on the + strand (11 NGG and 37 NRG
  hg38 contigs); and that a + strand PAM on a contig's last bases is found by no search (8 NGG
  and 31 NRG contigs), these last two only on alt, random or unplaced contigs. These are engine
  limits, in 2.8.0 too; the engine and the published indexes are unchanged.
- **A known limit, stated with its scale: at a split multi-allelic SNP site only the last record's
  ALT is searched.** At a position with several biallelic SNP records only the last one's ALT
  reaches the enriched genome and the stores, so an off-target that needs an earlier one is not
  found, or is reported at a lower score, without its carriers (a VCF
  line that lists several ALTs itself is coded with all of them). On the HGDP + 1000 Genomes
  panel, 2,486,165 of its 127,666,429 SNP records (1.95 %), at 2,441,139 positions, are not coded
  for this reason. Per guide (NRG, 4 mismatches + 1 DNA + 1 RNA bulge, per-sample, genome-wide)
  this leaves 3 to 7 sites whose true CFD puts them in the top-1000 out of it or understated
  there, and at most one site reaching CFD >= 0.5 in the five guides tested (the README's, ACTGA,
  TRAC, EMX1 and VEGFA site 3; the one is EMX1's chr17:12179615, 11 haplotypes, CFD 0.508), and 52
  to 324 rows per guide (99 % of them at CFD < 0.1) name an individual who carries such an ALT,
  read as the reference base, for a sequence they do not have. docs/INDEX_PROVENANCE.md and
  METHODS section 2 give what was measured and how: on chr22, 45,837 of 1,757,775 SNP records
  (2.6 %) are not the last at their position, 5,104 with AC ≥ 41 and 1,566 with AC ≥ 818, counted
  in the normalized source VCF; and, read in the shipped enriched genome, registry, genotype store
  and dictionary at six such positions, the earlier ALT is absent from each, up to AC = 8,179
  (`rs807755` T>A at chr22:19142014, whose position the stores hold as T>G at AC = 1). This is not
  new: 2.8.0 and every earlier release behave the same (the SNP dictionaries have always kept only
  the last record of a position, and the enriched genome since CRISPRitz 2.6.0, 2021), and 2.8.1
  does not change it. It will be fixed, with rebuilt indexes, in the next release.

- **Release docs (maintainers): the CRISPRitz pin of the Bioconda recipe is bounded, and the
  version sweep compares like with like.** `docs/RELEASING.md` and the `release-crisprme` skill
  ask for `crispritz >=X,<Y`, below the next CRISPRitz that changes the index format or the
  enricher: `>=2.9.1,<2.9.2` for 2.8.1, which reads index format 1, where the CRISPRitz planned as
  2.9.2 writes format 2 and enriches multi-allelic sites another way. With a bare `>=` the solver
  would install that engine beside 2.8.1, which cannot read the indexes it builds:
  `build-index-only` fails, and a bulge search refuses such an index when it is reused. The
  checklist's version sweep asked the Dockerfile's `crispritz_ref`
  (v2.9.1) to read CRISPRme's version (2.8.1), which no correct release could pass; it now asks it
  to equal `install_from_source.sh`'s `CRISPRITZ_REF` default, which
  `PostProcess/test_install_from_source.py` checks. The release docs also said the Dockerfile
  carries no CRISPRme version, while its header comment names the release, and
  `scripts/prepare_release.py` bumps `crisprme.py` alone: a release that followed them would have
  left the comment at the previous version, as it read 2.4.0 at every tag from v2.5.0 to v2.7.8.
  The sweep now asks for it, `docs/RELEASING.md` and the skill bump it by hand with a command the
  same test runs, and the test fails while the comment names another release than `crisprme.py`.
- **`docs/RELEASE_CHECKLIST.md` Gate B runs the engine checks on the release's own CRISPRitz**
  (maintainers). CI runs `test/index_flex/check_index_flex.py`, the SNP + indel oracle
  (`test/indel_snp_oracle/run_oracle.sh`) and `scripts/check_alt_pam.py` on search results only
  in `validate-benchmarks.yml`, with the branch overlaid on the published image: for 2.8.1 that is
  2.8.0's, with CRISPRitz 2.9.0 where 2.8.1 ships 2.9.1. There index_flex passes both K = 8 cells
  by refusing them, as on any engine without `--prune-pam`, and still prints `INDEX FLEX PASS`.
  The local gate's step 4b runs the three on the release image, amd64 and arm64, and fails unless
  both K = 8 cells read "same results as" (a dedicated index, and NRG), the oracle prints
  `ORACLE PASS` and `check_alt_pam.py` passes step 4's tables. Trap T-42 in the checklist.
  `PostProcess/test_ci_workflows.py` pins the step and its greps to what the checks print.

- **In a population-level report an indel (or MNV) row's Observed cell reads `N carrier(s)`**, not
  `N carriers (>=1 of K vars, poss. chimera)` as a multi-variant SNP row does, now that such a row
  can name the SNP beside its indel: its carriers are resolved one by one, CONFIRMED where each is
  placed on its phased haplotype and PUTATIVE where the phase is unknown (an unphased call, an MNV).
  On an install without SNP genotypes (`download --what index --no-genotypes`) a SNP+indel row still
  lists every carrier of the indel, with or without the SNP (PUTATIVE in `indel_snp_cooc.tsv`), as
  in 2.8.0. The README and METHODS section 7 say so.

- **A known limit, stated with its scale: a SNP row lists a carrier whose haplotype holding its SNPs
  also carries an indel inside the target.** A SNP row's carriers are resolved from SNP genotypes
  only, so an individual whose haplotype holding the row's SNPs also carries an indel inside the
  target is still listed, though its own sequence there is the indel's (reported on the indel row
  when it is in budget). On chr22 of the HGDP + 1000 Genomes panel (per sample, NRG, 4 mismatches +
  1 DNA + 1 RNA bulge, five guides) this affects 2.2% of SNP row-blocks (990 of 45,921, 194 in the
  integrated results), and 545 of them have no listed carrier that holds the sequence; with no
  bulges, 12 row-blocks. It only over-lists, no site is lost, and 2.8.0 behaves the same. METHODS
  sections 4 and 8 now say so; it is fixed in the next release.

- **A known limit, stated with its scale: on an index without the dict-less tiers, a
  `--per-sample` search can still report a dense window by its greedy worst-case alignment, whose
  listed carriers need not carry every variant in it.** `--per-sample` reports an off-target only
  when a real individual carries it, never a worst case put together from alleles that different
  individuals carry (2.7.10), on the observed-haplotype path, which reads the dict-less tiers. An
  index built without `--samplesID` (such as the one the benchmark `complete-test` builds, so the
  one the README's self-test leaves) has only the classic per-sample dictionaries, and a
  per-sample search of it takes the classic path, which still reports a window of more than
  `CRISPRME_IUPAC_CAP` variants by its greedy worst-case alignment, flagged in
  `High_variant_density_region`, with the carriers of any allele it takes. On the NGG index the
  self-test builds (`NGG_2_hg38_chr22+hg38_1000G`, chr22 of the benchmark's phased 1000 Genomes
  VCF), the README's guide with the `20bp-NGG-SpCas9` PAM, 4 mismatches, 1 DNA and 1 RNA bulge, at
  the default `CRISPRME_IUPAC_CAP`, gives 5 such rows (chr22:22410074, 22687072, 22687116, 22698190
  and 22888934, all on the - strand, 8 to 13 variants each, 4 mismatches and 2 bulges, CFD at most
  0.001). They name 102 individuals as carriers 114 times, and each time the carrier lacks one of
  its row's variants: 342 of the run's 56,730 SNP-row carrier listings (a row lists its carriers
  once for each of its three alignments). After `build-index-only --samplesID` the same search
  returns exactly those 5 rows fewer, and every carrier it lists has all of its row's variants on
  one phased haplotype. The `complete-search` banner and the report's Search mode row say so, and
  to rebuild the index with `build-index-only --samplesID` or use a prebuilt one, as the README and
  METHODS section 5 do; the report's legend (its Observed entry) and the caption of its top-1000
  tables, the `--per-sample` help, METHODS section 7 and `docs/HGDP_1KGP_PHASED_INDEX_METHODS.md`
  state the limit. When no dataset of the search has the tiers, such a row of two or more SNPs
  reads `N carriers (>=1 of K vars, poss. chimera)` in the report's `Observed` column, as in a
  population-level search; the report cannot tell which dataset a row comes from, so beside a
  dataset with the tiers it still reads `N cis carriers`, and the legend and the caption say why.
  Results are unchanged. Pre-existing: 2.8.0 behaves the same; it is fixed in the next release.
  Covered by `PostProcess/test_build_index_only_atomic.py` (the banner) and
  `PostProcess/test_generate_report.py` (the report).
- **A known limit, stated with its scale: on a row of several variants, the rsID and
  allele-frequency lists are not in the order of its variants.** The post-analysis writes a row's
  variant, rsID and AF lists one to one, in the variants' order, and the merge of a cluster's rows
  (`remove_contiguous_samples.get_best_targets`) sorts each of the three on its own, as text, and
  keeps each value once. So in `integrated_results.tsv` and the alternative alignments the n-th
  item of `Variant_rsID` or `Variant_MAF` need not belong to the n-th variant of
  `Variant_info_genome`, and two variants of one frequency show it once. A `--per-sample` search
  of the README's guide (`20bp-NGG-SpCas9` PAM, 4 mismatches, 1 DNA and 1 RNA bulge) on the
  self-test's index rebuilt with `build-index-only --samplesID` lists chr22:16858220 with the
  variants `chr22_16858239_C_G,chr22_16858242_G_T` and the frequencies `0.000981162,0.805338`,
  where the first variant's is 0.805338 and the second's 0.000981162, and two of its seven
  multi-variant rows give one frequency for two variants. On ACTGA (`ACTGAAATCTGTAAGCAGGC`, NRG,
  4 mismatches + 1 DNA + 1 RNA bulge, per sample, genome-wide, on the HGDP + 1000 Genomes index),
  953 of 1,967 rows of two or more SNPs and 118 of 293 rows of an indel and one or more SNPs list
  their rsIDs in another order than their variants (in the highest-CFD columns). The report's MAF,
  the lowest frequency of the list, does not change; the rsIDs its `Variant` column gives after the
  variants, and the rsIDs and AFs of `observed_haplotypes.tsv` and of a site's haplotype table in
  the report, come in the list's order. METHODS section 8 states the limit. Pre-existing: 2.8.0 and
  every release since early 2022 behave so, the 2.1.x releases this changelog lists among them
  (before 2.4.0 each list came in an arbitrary order); it will be fixed in the next release.
  Covered by `PostProcess/test_generate_report.py`.
- **A known limit, stated with its scale: an indel (and, on an index without the dict-less tiers, a
  SNP) whose record has `AF` at another place in `INFO` than the VCF's first record has no allele
  frequency.** CRISPRitz `add-variants`, which writes an index's indel log and classic per-sample
  dictionaries, looks for the `AF` key in the VCF's first record only and reads every record's `AF`
  at that place in `INFO`, so a record that has it elsewhere gets none: its indel has no frequency
  on any index, nor its SNP on an index without the dict-less tiers (with them a SNP's frequency is
  the registry's, which `add-variants` does not write), and the report's MAF leaves it out. A VCF
  merged with `seq_script/merge_panels/merge_vcf_panels.sh` has such records, since a site of one
  source has fewer keys before `AF` than a site of two: the retired `NRG_3_hg38+hg38_1000G2021_HGDP`
  index, built from such a merge, has no `AF` for 14,567,429 of its 15,583,931 indels (224,981 of
  the 232,384 of chr22). Of the shipped indexes only HPRC's chrY is affected, whose VCF has `AF` at
  five places: its log has none for 91,950 of its 102,665 indels. The HGDP1kGP index and HPRC's
  other chromosomes have an `AF` for each of their 17,192,381 and 12,000,599 indels, as the
  self-test's 1000 Genomes index has for its 64,528 indels and 993,880 SNPs. The mega's VCF has no
  `INFO/AF` at all, only `AF_<dataset>` and `AF_max`, so none of its 13,853,761 indels has one and
  the MAF of a row of an indel alone is blank there; the `indel_af.tsv` companion gives their
  per-dataset frequencies. The report's MAF note (and, for a dataset without the dict-less tiers,
  its Search mode and Allele-frequency basis rows and its legend's MAF entry, as the
  `complete-search` banners), the README's MAF column and `--per-sample` text, METHODS sections 3, 7
  and 8, `docs/DESIGN_mega_index.md`, the gaps of `docs/INDEX_PROVENANCE.md` and the VCF
  requirements of `docs/INPUT_FORMATS.md` (with a check) now say so, and the header of
  `merge_vcf_panels.sh` and `seq_script/merge_panels/README.md`, which said that the enricher reads
  the pooled `AF` by its exact key, and a comment of `merge_mega_sites.sh`, which said that the
  plain `AF` it writes gives indels the global `AF_max`, say what the enricher does. Results are
  unchanged. Pre-existing: 2.8.0 behaves the same; it will be fixed in the next CRISPRitz release
  (HPRC's chrY log needs rebuilding with it). Covered by `PostProcess/test_generate_report.py` and
  `PostProcess/test_build_index_only_atomic.py`.
- **METHODS section 2 says what a sites-only panel's registry holds for carriers and
  homozygotes.** It said that the carrier and homozygote counts of the mega index are reported as
  Hardy–Weinberg expectations from the allele frequency, flagged as estimates, and
  `docs/DESIGN_mega_index.md` and `seq_script/merge_panels/README.md` said so too. None is
  estimated: `compile_registry_from_info_af` (`build_mega_registry.py`) stores 0 for both, beside
  the exact allele frequencies, and marks the registry as aggregate (`aggregation` `info_af`, and
  `aggregate_af_only` for each dataset), from which the population-summary companion gives them
  as NA; the report shows no carrier or homozygote count from the registry, and the carrier
  overlay of `targets-scoring` prints the stored 0. METHODS sections 2 and 7, the two docs and the
  README's `targets-scoring` section now say so (the overlay gives each variant's carrier count
  over the panel and each dataset's highest allele frequency, not a carrier count per dataset, as
  the README said). The code is unchanged: it has stored 0 since the mega index came, in 2.5.2,
  whose METHODS already said otherwise. Covered by `PostProcess/test_registry_from_info_af.py`.

### Fixed
- **One indel off-target could be reported on every chromosome, each time with that chromosome's real
  rsID, allele frequency and carrier samples.** Every CRISPRitz targets file carries a `#` header, and
  `post_analisi_indel.sh` copies the merged indel file's first line as the header of each
  per-chromosome subset — it is the only stage that does so, which is why only the indel leg was
  affected. Two filters read that header as a target and dropped it:
  `pam_filter.py` guarded headers with a column count, but the CRISPRitz header has all 10 columns, so
  its `DNA` column was taken for a PAM region and rejected; and the `--max-total-edits` cap compared
  `$10` (`"Total"`) against the numeric cap as strings. With the header gone, `head -1` returned the
  first *data* row, and that single row was prepended to all ~23 subsets. Nothing rejected it, because
  every chromosome's fake genome starts at coordinate 0 with near-uniform windows, so the indel lookup
  (keyed on the fake position alone) resolved it against whichever chromosome was running and overwrote
  the `Chromosome` column with that one. One raw search row therefore became one correct plus N phantom
  report rows, each indistinguishable from a genuine annotated variant off-target. Measured genome-wide
  on `ACTGAAATCTGTAAGCAGGC` at NRG 4+1+1 over HGDP+1kGP: 8 phantom rows on a dedicated NRG index and 11
  on a pamless index, against an identical justified core of indel rows; because the injected row is
  whatever lands at line 1, the count varied with the index. `pam_filter.py` and the edits cap now keep
  `#` lines, `post_analisi_indel.sh` prepends only an actual header, and the indel post-analysis rejects
  and counts rows carrying another contig's label. The injected row also moved one legitimate row's
  CRISPR-Bulge score by one unit in the last place: scoring runs in fixed-size batches, so an extra row
  changes a batch's contents and with it the order of the reductions inside it. That score now agrees
  across indices. The SNP leg was never affected. Covered by
  `PostProcess/test_indel_header_injection.py`.
- **A chromosome with SNPs but no indels no longer aborts the whole search** (a regression in this
  release's CRISPRitz pin, caught before shipping). The enricher builds each chromosome's fake-indel
  genome from the indels some sample carries, so a chromosome with none gets an empty genome;
  `buildTST` cannot index it and leaves that `_INDELS` sub-index without a `.bin`, and CRISPRitz 2.9.1
  -- rightly, for a broken index -- refuses to search such a directory. One SNP-only chromosome
  therefore failed the entire run, reported as an SNP post-analysis failure, where 2.8.0 had silently
  returned the correct answer: no indel off-target there. Reproduced through the real CLI on chr21
  (23,235 SNPs, no indel) + chr22 (2,891 indels): 2.8.0 exits 0 with 284 rows, 2.8.1 without the fix
  exits 1 with none. `pool_index_indels.py` no longer hands an empty fake genome to `buildTST`, and
  `pool_search_indels.py` skips a chromosome whose indel log records no indel, tolerating the missing
  part file for that chromosome only. With the fix the same run exits 0 with a report byte-identical
  to 2.8.0's. An index that is empty although its log lists indels is still a failure, and still
  reported as one. Covered by `PostProcess/test_indel_empty_chromosome.py`.
- **`NRR_3_hg38+hg38_mega` is republished: the 2026-10-27 archive found no indel off-target at
  all.** Measured in the archive itself (downloaded; SHA-256 equal to the Hub's): its `_INDELS` holds
  24 sub-indexes and **0** `.bin` files, and its `log_indels_hg38_mega` logs are header-only. It was
  indexed from a mega fake-indel genome that predates the sites-only fix (#191) -- every chromosome's
  FASTA a bare header -- by a script that bypassed `seq_script/merge_panels/mega_build_indels.sh`;
  `buildTST` crashed on each empty genome and nothing checked. Every NRR mega search therefore
  reported reference and SNP off-targets only, and on 2.8.0 said nothing. It also damaged
  `NRG_3_hg38+hg38_mega` in a shared working directory: an install replaces each `Dictionaries/`
  directory, so it swapped NRG mega's 419 MB of indel logs for the empty ones, and NRG mega then lost
  its indel off-targets too. The replacement's `_INDELS` is rebuilt with CRISPRitz 2.9.1 from the
  2026-10-10 mega kit genome -- which reproduces the published NRG mega `_INDELS` byte-for-byte, 32 of
  32 files -- giving 67 `.bin` across 24 sub-indexes, and its `Dictionaries/` + `samplesIDs/` are
  taken from the published NRG mega archive, so both mega archives now install identical
  dictionaries. Its SNP index is unchanged. Measured genome-wide (sites-only, 4+1+1): the published
  archive gives **0** indel off-target rows on 2.8.0, the replacement 2,081,489 on 2.8.1; and on
  each of the 24 indel sub-indexes, the replacement's NRR targets filtered to NRG equal the
  published NRG mega's exactly (1,131,494). **If you downloaded `NRR_3_hg38+hg38_mega` before
  2.8.1,** remove `genome_library/NRR_3_hg38+hg38_mega{,_INDELS}` and download it again; that also
  restores NRG mega's indel logs where the two share a working directory. Every other published
  variant archive was checked the same way and is complete. A new release gate (T-40) checks this in
  the archive for every variant index.
- **`NRR_3_hg38+hg38_HPRC` is republished so that it defaults to per-sample analysis, like
  `NRG_3_hg38+hg38_HPRC`.** Its index is complete, but its registry was built before the
  `data_type`/`phased` stamps were added, and `complete-search` picks the default mode from that stamp
  (per-sample only on `genotyped-phased`). An NRR HPRC search therefore ran population-level --
  no named carriers, no CONFIRMED cis phasing -- on a phased panel, without saying so, and installing
  it next to NRG HPRC replaced NRG HPRC's stamped registry and changed its default too. The
  replacement changes only `Dictionaries/`, taken from the published NRG HPRC archive; the registry
  data itself is unchanged. Passing `--per-sample` explicitly was never affected.
- **Both `NNN_3` archives are republished, rebuilt with the CRISPRitz 2.9.1 builder.** The archives
  uploaded on 2026-10-25 predate the genomic-`N` flank fix, so they lack every target whose 3-nt
  flank holds an assembly `N`. 2.8.1 never reports a target with an `N` inside its PAM (the
  post-search PAM filter now drops it, and under `--prune-pam` the engine already does), so a 3-nt
  PAM gives the same report on the old and the rebuilt archives: `NGG`, `NRG`, `NRR` and the
  unconstrained `20bp-NNN-NO-PAM` alike. The 2026-10-25 `NNN_3_hg38+hg38_HGDP1kGP`, downloaded and
  searched with NRG `--prune-pam`, reproduced the dedicated NRG report byte-for-byte genome-wide. A
  shorter 3′ PAM under `--prune-pam`, such as `20bp-NG-SpCas9NG`, does change: the old archives miss
  each site whose base just past the PAM is an `N` (at an assembly-gap edge, and in the indel index,
  whose fake-indel genome has an `N` every ~56 bases), and the rebuilt ones report it, as a
  dedicated index for that PAM does. On a synthetic genome with four gap-edge sites, an NG
  `--prune-pam` search gave 1 row on an index from the old builder and 5 on one from the new
  builder, byte-identical to a dedicated NG index. The rebuild uses the old build's own inputs and
  changes the index only where the fix predicts: 1,222 of the reference index's 1,628 bins
  (+145,540 B) and 1,221 of the variant index's (+106,849 B), on exactly the 66 contigs that contain
  `N` and on none of the other 389; and the whole indel index, whose 23 contigs are cut by `N`
  every ~56 bases by construction (222 bins become 245, +2.1 GB). Built independently on two nodes,
  the reference index is byte-identical. Searched genome-wide by a 2.8.1 release candidate (NRG
  `--prune-pam`, 4 mm + 1 DNA + 1 RNA bulge, per-sample), the rebuilt pair matches the gate's
  report in every column but `Annotation_COSMIC`, which
  differs only because that run used freshly downloaded annotations, where COSMIC stays off until
  its licence is attested. The released 2.8.0, searching chr22, gives byte-identical reports on
  the old and the new reference index, with NRG and with NNN, but only because no hit there has an
  `N` in its PAM: use the rebuilt archives with 2.8.1 or later. 2.8.0 keeps the targets with an
  `N` in their PAM that the rebuild adds (it has no `--prune-pam`, ignores the flag, and its
  post-search PAM filter lets the `N` through), and what a search that reaches one does depends on
  its CRISPRitz. On 2.9.1 it fails in post-analysis (`ValueError: substring not found`). On 2.9.0,
  which 2.8.0's image and its `install_from_source.sh` build, the engine writes such a target cut
  short at its `N`, so the search fails in post-analysis (`IndexError: string index out of range`)
  or, with RNA bulges only, finishes and reports the target as a 0-mismatch, 0-bulge off-target
  with a 21- or 22-nt protospacer+PAM. On the synthetic gap-edge genome, reference-only, an index
  from the new builder made 2.8.0 exit 1 at 2 mismatches + 1 DNA + 1 RNA bulge, with NRG and with
  NNN, on either engine (one from the old builder gave 2 and 3 rows); on 2.9.0 with
  `--bDNA 0 --bRNA 1` it gave 4 NRG rows where the old builder's index gave 2, three of them such
  short rows with CFD 0.259, one in place of a real 1-bulge alignment. Genome-wide, the NRR search
  in the post-search PAM filter entry below meets 1 such reference target, 1 variant target and
  93,820 indel targets. If you searched the rebuilt `NNN_3` with 2.8.0, run that search again with
  2.8.1. The variant archive grows from 108.4 GB to 109.5 GB. Hugging Face has served the rebuilt
  archives since 2026-10-30. With 2.8.1 there is nothing to do unless you downloaded `NNN_3`
  before the replacement on 2026-10-30 and search it with `--prune-pam` and a PAM shorter than 3
  nt; then remove `genome_library/NNN_3_hg38`, `genome_library/NNN_3_hg38+hg38_HGDP1kGP` and its
  `_INDELS`, and download again (`download` skips an index that is already installed).
- **A PAM of any length other than 3 could be handed the 3-nt PAM-less index.** The three scans
  that pick an index (the reference scan, the variant scan and the precomputed-variant detection)
  globbed the requested PAM and then a literal `NNN_*`, whatever the PAM's length, and kept the
  smallest sufficient bulge budget. So with `NNN_3` installed (published since 2026-10-25) and no
  dedicated index winning, a search with SaCas9's 6-nt `NNGRRT`, SpCas9-NG's `NG` or Cas12a's
  `TTTV` ran on an index whose stored flank cannot serve it. Reproduced on the released 2.8.0 with a
  synthetic genome holding three planted SaCas9 sites: with `NNN_2` installed the run reported
  `Reference index present (NNN_2_synth)` and failed with `Error on reading the PAM, input char is
  not an IUPAC nucleotide`, where an empty library builds `NNGRRT_2` and finds all three. 2.8.1,
  in the same layout, builds `NNGRRT_2` and returns the same three rows. The scans now share one
  resolver that takes a PAM-less stand-in only when its name is all `N` at the PAM's width (or,
  under `--prune-pam` and for a 3′ PAM, wider) and it was built for the PAM's side of the guide
  (next entry), so a dedicated PAM that merely begins with `N`s, such as the shipped `NNNRRT`, is
  never taken for one either. Covered by `PostProcess/test_index_resolution.py`.
- **A PAM-less index built for the other side of the guide could answer a search, which then found
  nothing.** An all-`N` index stores its flank where the PAM file it was built from puts the PAM,
  and the engine reads the flank on the side the search's PAM file names. The resolver above took
  an all-`N` index of the PAM's width (or wider, with `--prune-pam` and a 3′ PAM) whichever side
  it was built for, as 2.8.0's `NNN_*` glob did, and the search then reported no off-targets and
  exited 0. On a synthetic genome with three planted sites, reference-only, 2 mismatches + 1 DNA +
  1 RNA bulge, Cas12a's `TTTV` on an `NNNN_2` index built from an all-`N` 3′ PAM file returned
  0 rows, with or without `--prune-pam` and with or without `--index-path`, where a dedicated
  `TTTV_2` index finds the three; an 8-nt 5′ PAM on a 3′-built `NNNNNNNN_2`, and `NGG` on an
  `NNN_2` or `NNNN_2` built from a 5′ all-`N` PAM file, returned 0 rows too. CRISPRme now reads
  the side from the index's `.pam_build`, which `build-index-only` writes and, from this release,
  so does a search that builds an all-`N` index; an index without one (built by a search before
  2.8.1, or by `crispritz.py` itself) is taken for a 3′ build at the widths of the published ones,
  3 and 8, and at any other width the search builds its dedicated index (the entry on an index
  taken only for the side it was built for, below). With no index left for its side, a search
  builds a dedicated one, as for any missing index, and under `--index-path` stops with
  `no matching reference index`, naming the all-`N` index it did not take and why. Without
  `--index-path`, the `TTTV` and `NGG` searches above now build the dedicated index and report its
  3 rows, byte-identical to a search of it. A search whose PAM is itself all-`N` builds its index
  under the name an all-`N` index of that width has, and searched one built for the other side
  under that name as if it had built it: `20bp-NNN-NO-PAM` on an `NNN_2` built from a 5′ all-`N`
  PAM file reported no off-targets and exited 0, where a 3′ build gives 4 rows. It now stops there
  and says to move that index out of the way. A 3′ build serving a 3′ PAM, and a 5′ build serving
  a 5′ PAM of its width, are chosen as before, one a search built included: on a synthetic genome
  with three planted Cas12a sites, the 5′ `NNNN_2` a `27bp-NNNN-5p` search builds serves `TTTV`
  with or without `--prune-pam` under `--index-path`, 3 rows, the dedicated `TTTV_2` index's. A 5′
  all-`N` index that a search built before 2.8.1 records no side, so a 5′ search refuses it and
  says so: run `build-index-only` with the PAM file it was built from, the same `--genome` and its
  bulges, which finds it in place and records the side. `build-index-only` no longer records a PAM
  file over an all-`N` index whose `.pam_build` names the other side, which, now that a search
  reads that record, would make a search on its real side refuse it and one on the other side find
  nothing; it stops and says to build in another working directory. No published index searched
  with a shipped PAM file reached any of this (the shipped 5′ PAMs are 4 nt, and the published
  PAM-less flanks are 3 and 8 nt, all built for the 3′ side). A PAM-less index you built yourself
  could: if you searched one with a PAM on the other side, run that search again. Covered by
  `PostProcess/test_index_resolution.py`, `PostProcess/test_bulge_cap.py` and
  `PostProcess/test_build_index_only_atomic.py`.
- **A PAM-less index searched without `--prune-pam` kept targets with a genomic `N` in their PAM,
  and the search then crashed.** With `NNN_3` serving an NRR (or NRG) search and no `--prune-pam`,
  the post-search PAM filter (`pam_filter.py`, in releases since 2.2.0) treated an `N` in a target's
  PAM region as matching any base, so it kept targets a dedicated index never returns: CRISPRitz
  stores a genomic `N` as a code that matches nothing, so neither a dedicated nor a `--prune-pam`
  search reports one. Genome-wide, NRR, 4 mismatches + 1 + 1 bulge, HGDP+1kGP per-sample, the
  filter kept 1 extra reference target, 1 extra variant target and 93,820 extra indel targets (an
  assembly-gap edge, and the `N`s that separate the windows of the fake-indel genome), exactly the
  targets with an `N` in their PAM region, and the SNP post-analysis then failed on the `N`
  (`cluster.dict.py`: `ValueError: substring not found`, `ERROR: off-targets post-analysis (snps)
  failed`). A reference-only search failed the same way, in its reference post-analysis (`ERROR:
  off-targets post-analysis (reference) failed`). Only an index that stores such targets reaches
  this: a PAM-less one from the CRISPRitz 2.9.1 builder, such as the republished `NNN_3` (above);
  the old builder dropped them. A target's `N` now matches nothing, at every position of the PAM,
  even an unconstrained one, so an unconstrained `20bp-NNN-NO-PAM` search on such an index, which
  kept these targets and failed the same way, now drops them too. The filter is unchanged for
  dedicated indexes and under `--prune-pam`, whose targets never carry an `N` there (it dropped 0
  in every such arm). With `--prune-pam`, `NNN_3` and `NNNNNNNN_3` were already byte-identical to
  a dedicated NRR index on that search: 386,012 rows, the alternative alignments and observed
  haplotypes included. Covered by `PostProcess/test_indel_header_injection.py`.
- **`complete-test` passed a flag that did not exist.** The brute-force benchmark command included
  `--bmax`, which `complete-search` has never had — it recomputes bMax from the per-type budgets — so
  the argument was discarded unread. Harmless until unknown flags started being rejected, which then
  broke every benchmark. The flag allowlist was checked against the help text and against what the
  parser reads, but not against the commands this repo builds, so a dead flag in a caller could only
  surface by running the benchmarks; that gap is now a static test.
- **The documented install self-test tested nothing, and `validate-test` then failed with a
  traceback.** README §1.3, §3.2 and the installer's last line presented `crisprme.py complete-test
  --chrom chr22` followed by `validate-test` as a self-test that downloads chr22 and compares with
  the brute-force ground truth. That benchmark mode runs only with `CRISPRME_ALLOW_ONDEMAND_BUILD=1`
  set (`--vcf_dataset` does not select it, whatever the help said). Without it, `complete-test`
  looked for a prebuilt index, found none in a fresh folder and exited 0 having tested nothing,
  and `validate-test` then stopped with two tracebacks (`FileNotFoundError: ... vcf.config.test.txt`,
  then `OSError`). The README (§1.3, §2.2.2, §2.2.3, §3.2), both commands' `--help` and the
  installer now give the commands CI runs:
  `CRISPRME_ALLOW_ONDEMAND_BUILD=1 crisprme.py complete-test --chrom chr22 --vcf_dataset 1000G`,
  then `crisprme.py validate-test --chrom chr22`. Where that run has left nothing to check,
  `validate-test` says so in one line, naming both commands for the chromosome it was asked to
  check (the chr22 pair without `--chrom`) and saying that in Docker its variable goes with `-e`,
  and exits 1; any failed validation now exits 1 without `crisprme.py`'s `OSError` traceback after
  `validate.py`'s own report. A benchmark whose brute-force reference covers chr22 only (the
  Cas12a one and the single-"n edits" ones) is now skipped on any other chromosome and on a
  whole-genome run, saying `SKIPPED: its brute-force reference covers chr22 only`. It used to be
  compared there, with every CRISPRme site off chr22 counted as extra: after the chr21 run that
  line names, `validate-test --chrom chr21` reported `[cas12a_hbg] FAILED` (223 extra sites) where
  it now ends `1 passed, 0 failed, 5 skipped`. Validation on chr22 is unchanged. In Docker, the
  only route on macOS, the variable must be passed with `-e`: set in front of `docker run` it
  stays on the host, and the run tests nothing. README §1.2 and `docs/DOCKER_QUICKSTART.md` now
  give that form. Also in the README: §1.3 clones the `v2.8.1` tag rather than `main`, and §1.2
  says the image is built from source (CRISPRitz v2.9.1 compiled in it) and gives its download and
  on-disk sizes separately. Covered by `PostProcess/test_validate_test.py`.
- **An index still being built could be selected as if it were finished.** A build takes
  `<dir>.lock`, and `index-genome` then creates the index directory and writes one `.bin` per
  chromosome, so for the whole build a half-written index is indistinguishable from a complete one
  by name. A run starting in that
  window printed `Reference index present` and searched a **partial** index — fewer off-targets, no
  error, exit 0 — and did so even when a complete, sufficient index sat right beside it. The scan now
  skips any candidate whose build lock is held, and any directory holding no `.bin` at all, and the
  run waits for that build instead, under `--index-path` as well. A symlinked index directory, as a
  library shared between working directories uses, still counts: the check follows the link. Index
  choice on a finished library is unchanged.
- **A build lock left by a run that died stopped every later run that needed the same build.** A run
  that builds a shared output (an enriched genome, a genome index, an INDELS index) holds
  `<output>.lock` while it writes it, and every other run that needs that output waits for the lock
  to go. In 2.8.0 that wait had no end: a run killed mid-build (SIGKILL, an OOM kill, a container
  stop, a reboot) left its lock behind, and a later run needing the same output waited on it
  forever, or, for an index, took the partial one for finished (above). Each lock now holds an owner
  record (host, PID namespace, PID, start time), refreshed every minute while the build runs. When
  the owner is gone on this host (it died, is a zombie, or its PID now belongs to another process),
  the next run takes the lock over and builds the output again from scratch; from another host or
  container, where the PID cannot be checked, it does so once the record has gone 15 minutes without
  a refresh. With `--index-path`, which never builds a reference index, the run stops instead with
  an ERROR that names the partial index and the command that clears it. A build stopped on this host
  (Ctrl-Z, `kill -STOP`, a SLURM suspend) is waited for however long. A run ended by Ctrl-C, a
  SIGTERM (`scancel`, a SLURM time limit) or a hangup leaves its lock for that takeover rather than
  releasing it, since a released lock would hand on a half-written output as finished. A build
  stopped for 15 minutes or more where no other run can check it (in another container or on
  another host) can lose its lock; resumed, it ends with an ERROR once its build step returns and
  uses none of what it built, so a library shared across hosts or containers must not have a build
  suspended that long. While it waits, a run notes in `log_verbose.txt` who holds the lock and what
  to do. A lock with no record, as 2.8.0 takes, is never broken by age, since a 2.8.0 run may still
  be building under it: the run waits and says every five minutes how to clear it. Covered by
  `PostProcess/test_index_resolution.py`.
- **The RAM thread guard sized a search served by a PAM-less index as if it were a dedicated one.**
  It chose its memory model from the requested PAM, so an NRG bulge search served by an all-N index
  (`NNN_3`, or a wider flank under `--prune-pam`) was sized as constrained (4 GB base, 0.8 GB per
  thread) instead of PAM-less (12 GB base, 2.2 GB per thread), and could be given more threads than
  the host's memory holds, and be OOM-killed. A bulge search is now sized by the index it actually
  searches. So is a variant search with no bulges that lacks its whole enriched genome (a
  download), which searches its variant index. Any other search with no bulges scans the genome
  FASTA, opens no index, and is sized as before. Only the thread count changes, never the results.

- **A downloaded variant index warned that its genotype store was missing right after installing
  it.** The "no `genotypes_<vcf>.tar.gz` companion ... per-sample Samples degraded" note was written
  as the `else:` of the shared-reference-index `try`/`except`, so it fired whenever *that* download
  succeeded — an unrelated event. It was wrong in both directions: false on a complete download, and
  silent when the companion really was absent but the reference index was already installed, so its
  block never ran. The note now follows the companion fetch's own result, and distinguishes
  "genuinely absent" from "the fetch errored" — the latter already reports itself, and calling it
  absent would be wrong.

- **A search that legitimately found nothing was reported as a failure.** Three places sized a
  CRISPRitz targets file with `-s` or `wc -l` to decide whether the search had found anything. Those
  are equivalent to counting data rows only while the file has no header — which was true only
  because the filter bug above was stripping it. With the header correctly preserved, a zero-hit
  search left a header-only file, the zero-hit short-circuit saw a non-empty file, and the run
  aborted with "the search found 1 raw off-target(s) but none survived post-analysis". The two bugs
  had been cancelling. All three sites now count non-header rows through one helper, which also
  handles a file that has no header rather than blind-skipping its first line. Caught by the Cas12a
  brute-force benchmark, whose chr22 result is genuinely empty.

- **`complete-test --chrom chr22` searched the whole genome, and the source installer started on
  macOS.** The README (§2.2.2, §3.2.1) and `complete-test --help` presented `complete-test --chrom
  chr22` against a downloaded index as a quicker single-chromosome test, but the prebuilt-index
  smoke never received `--chrom`: it searched every chromosome of the index's genome, so with
  `NRG_3_hg38+hg38_HGDP1kGP` it was a genome-wide variant search, with the 64 GB or more of RAM
  that §0 gives for one. On a two-chromosome genome it returned 10 rows on `chr22` and 10 on
  `chrA`. The smoke now searches only the chromosome `--chrom` names. It runs the same search from
  a per-run view of the working directory in which that chromosome is the only one: a hidden
  `.crisprme-test-view-*` folder of symlinks to its FASTA, to its trees in every index the search
  could pick, to its `fake<chrom>` INDELS sub-index, to its fake-indel genome and to its indel
  log, so that the search does not load another chromosome's search or post-analysis data (the
  dataset-wide tier folders are linked whole). For a variant index without an INDELS index (that
  of a dataset without indels, or one whose build stopped before it), the search builds a
  throwaway one for that chromosome inside the folder, or finds no indel there to index, and
  leaves none in `genome_library`. Before it makes the folder, the smoke refuses each part of its
  dataset that `build-index-only` has marked unfinished and `complete-search` would refuse (see
  below), in one ERROR line that names its real path, with nothing searched and no
  `Results/crisprme-test-out` left behind. Nothing is copied, and the folder is removed when the
  run ends, on Ctrl-C, SIGTERM or SIGHUP too: a SIGTERM or SIGHUP sent to `complete_test.py` alone
  is passed on to the search, which is waited for (and killed after 10 s) before the folder goes,
  and a hangup that `nohup` ignores stays ignored, as without `--chrom`. Its rows are the
  whole-genome smoke's rows on that chromosome, identical in every column, as checked on each
  sequence of a synthetic genome with a phased variant index and on `chr22` with
  `NRG_3_hg38+hg38_HGDP1kGP`, both searched per-sample, the default on such an index; the one file
  it leaves out is the header-only `fake<chrom>_*.indel_snp_cooc.tsv` that the whole-genome run
  writes for a chromosome with indels but no indel off-target, which holds no row. There
  `--chrom chr22` took about 1.5 to 4 minutes and 5 GB of RAM at 16 threads, the whole genome 11
  to 17 minutes and 44 to 50 GB. A chromosome holding no off-target of the example guide, such as
  `chrM` with `NRG_3_hg38`, passes with an empty result, as the whole-genome test reports none
  there either (complete-search then writes no `integrated_results.tsv`). A chromosome the genome
  or the index does not have is refused before anything is searched, in one line naming those both
  have, and `crisprme.py` exits 2 without a traceback. Without `--chrom`, or with `--chrom all`,
  the smoke runs the search it always ran, and the benchmark mode is unchanged. The help, the
  no-index hints and the README say so, and the README's "Full Genome Test" runs
  `complete-test --thread 4`, since `complete-test` with no option only prints its help.
  `install_from_source.sh` now stops at once on macOS with one line pointing to Docker (README
  §1.2), instead of failing later on a solver or compiler error, and `environment.yml` and the
  README's source-build entry say Linux only. Covered by `PostProcess/test_complete_test.py` and
  `PostProcess/test_install_from_source.py`.

- **`--prune-pam` could run with pruning silently off.** `crispritz.py` builds its search argv
  explicitly from the options it recognizes, so a CRISPRitz build without `--prune-pam` does not
  reject the flag — it drops it, and the search runs unpruned over the whole PAM-less index. The
  post-search PAM filter still enforces the requested PAM, so the report came out right while the run
  read an index many times larger than it needed. `complete-search` now checks that the installed
  CRISPRitz can prune and fails with an explanation if not, rather than assuming it from the pin,
  which is overridable through `CRISPRITZ_REF` or an engine already on `PATH`.

- **"The error log is empty" checks passed after any job that ran to the end, whatever it had
  written.** A job that runs to the end renames its `log_error.txt` to `log_error_no_check.txt`, so
  a check of `log_error.txt` could no longer fail by then. CI's read-only-container smoke checked
  only `log_error.txt`, and printed PASS on this release's candidate although the reference-only
  search it runs had no report (`report.log`: a TypeError) and its error log held three lines. The
  smoke now checks whichever of the two files exists and requires the job's `<job>_report.zip`; the
  zero-hit check, whose job ends before the rename, checks the same way. `docs/DOCKER_QUICKSTART.md`
  and the web interface guide now name `log_error_no_check.txt` where they tell you to check the
  error log of a job that ran to the end, and say that a job still running, failed or with no
  off-targets keeps `log_error.txt`. The rename itself is unchanged.

- **The report manifest could stamp a hardcoded version.** The run manifest in the shareable report
  fell back to a literal `"2.8.0"` when a run recorded no version. It now resolves the real version,
  and reports `unknown` rather than a plausible-but-wrong number — this manifest is the IND
  traceability record.

- **The report manifest named the wrong search-engine version.** `crispritz_note` carried a hardcoded
  `(CRISPRitz v2.8.3)`, a literal that outlived three CRISPRitz pins, so every shipped manifest named
  an engine the install had never run. The manifest now carries a `crispritz_version` field resolved
  from the `crispritz.py` on `PATH` — the engine that actually ran — and `null` when it cannot be
  determined, with no version in the prose. The test that should have caught this was asserting the
  stale literal; it now asserts the property instead.

- **A search with no variant off-target never got its shareable report.** Every reference-only
  search, and any search in which no row carries a variant haplotype, ended its report step with
  `TypeError: cannot unpack non-iterable NoneType object` in `report.log`: no `<job>_report.zip`,
  `Building shareable report FAILED (non-fatal)` in `log.txt`, the "shareable report generation
  failed" WARNING in the error log, and `generate-report --result-dir` exiting 1 with the same
  traceback, while the web results page kept waiting for a report that never came. The
  observed-haplotypes companion returned a bare `None` when it found no variant haplotype to group,
  where its docstring and every other exit return `(None, [], {})`, the three values the report
  unpacks. It now returns those, and the report is built without the companion, as it already was
  for a variant search with no multi-haplotype site. Search results never changed, and the report
  of a search with variant rows is byte-identical. Present since 2.7.10. Covered by
  `PostProcess/test_generate_report.py`.

- **History page no longer crashes when a job is queued.** With every search slot busy, a queued
  job's `log.txt` exists (a queue note is written to it) but has no `Job\tStart` line yet;
  `read_job_info()` raised `StopIteration`, which aborted the entire History-table build — so running
  and completed jobs could not be opened until the queued job started. `read_job_info()` now returns
  `None` for a not-yet-started or missing log (the caller falls back to the `.Params.txt` mtime, the
  same stand-in the assembly path uses), and the per-job summary loop is guarded so a single not-ready
  or malformed job directory can never take down the whole table. (Reported by M. Tognon.)
- **Index/annotation download install is atomic and always structurally verified.** A partial or
  failed download never touches the final install location, and a failure surfaces a copy-paste log
  plus a Retry action instead of a silent or corrupt state. Two genome/VCF download behaviours change
  from 2.8.0, which wrote straight into `Genomes/<ref>` and `VCFs/<ds>`: a folder that is a symbolic
  link (for example to a shared copy) is replaced by the downloaded copy, with a NOTE, and the shared
  copy is left untouched; a folder that is a mount point (including a bind mount) is refused before
  the download starts, saying what to do instead, so `download --what all` stops at that component.
- **Every annotated search left its sorted annotations behind, about 1.7 GB each.**
  `complete-search` and `assembly-search` sort each `--annotation` / `--gene_annotation` into a new
  `crisprme_annot_*` folder in the working directory (`$CRISPRME_TMPDIR` if set), and
  `--personal_annotation` into a `crisprme_pannot_*` one. Nothing removed them, and the pipeline's
  last step gunzipped the plain `.bed` back into them: with the shipped annotations about 280 MB
  plus 1.4 GB per search, and one benchmark-mode `complete-test` left four of them, 3.4 GB. They
  are now removed once the command that made them is over, whether it succeeded or failed (an
  input error, a failed pipeline), and never another job's; `--keep-intermediates` keeps them, as
  its `complete-search --help` entry and the README now say. They are kept, as before, whenever
  the pipeline may still be running on them: after a Ctrl-C, on which `crisprme.py` kills only
  the `/bin/sh` it started the pipeline with (where `/bin/sh` is dash, as in the Docker and
  Apptainer images, an interrupt sent to `crisprme.py` alone, such as `kill -INT <pid>`, leaves
  the whole pipeline running to the end; where it is bash, as on RHEL-family hosts, that shell is
  the pipeline's own, and the step then running finishes on its own), and after a signal that
  killed the pipeline itself, whose workers may outlive it. Search results are unchanged. Covered
  by `PostProcess/test_annotation_tmpdirs.py`.
- **The default variant index could fail to download through Xet, and CRISPRme then gave up at
  once.** On 2026-10-31, `download --what index --index-name NRG_3_hg38+hg38_HGDP1kGP` failed three
  times in a row over an hour, from two networks and with hf_xet 1.7.0 and 1.8.0, with `File
  reconstruction error: CAS Client Error: Format error: I/O error: error decoding response body`
  after 7 to 13 minutes each (the failure is on Hugging Face's side and intermittent: the same
  file downloaded through Xet on 2026-10-18 and again later that evening). Fetched over plain
  HTTPS instead (Hugging Face serves every Xet file through its xet-bridge as well), it arrived
  whole: 27,703,992,074 bytes, SHA-256 `e7046dcd…`, as published. CRISPRme retried
  only a rate limit (HTTP 429) or a server error (5xx), so the first failure ended the download with
  that message and nothing else. Now an hf_xet transfer failure switches the download to plain
  HTTPS for the rest of the run (slower, but independent of Xet) and retries; other transport
  failures (a reset connection, a timeout, a body cut short in requests or httpx) are retried with
  the same backoff; and once the retries run out the error says it is usually a flaky network and
  to re-run the same command. HTTP answers a retry would only repeat (401, 403, 404) and local
  errors such as a full disk still fail at once. A download that works through Xet is unchanged.
- **Pipeline failure summaries are binary-safe.** `summarize_pipeline_failure()` now reads `log.txt`
  and `log_error.txt` with `errors="replace"`, so a single non-UTF-8 byte in a tool's captured
  stderr no longer raises `UnicodeDecodeError` and masks the real error.
- **`--personal_annotation` together with `--annotation` stopped the search before it began.**
  `complete-search` exited 1 with `cat: .../crisprme_annot_*/annotation.sorted.bed: No such file
  or directory` and `Error: Concatenating files failed`, so a personal annotation could only be
  used without `--annotation`. The personal intervals are added to the sorted `--annotation` as
  plain text, and since 2.4.0 that sorted file is bgzipped in its temp folder, which removes the
  plain copy the merge then looked for. The sorted annotation is now decompressed for the merge.
  The search's tables equal those of the same search given, as its only `--annotation`, the two
  files concatenated by hand with each personal name tagged `_personal`: the personal intervals
  appear in `Annotation_personal`. `--annotation` alone and `--personal_annotation` alone are
  unchanged. Covered by `PostProcess/test_annotation_tmpdirs.py`.
- **A search without annotations wrote two `gzip` errors to its error log.** Every
  `complete-search` run without `--annotation` or `--gene_annotation`, and every web search with no
  annotation enabled, ended with `gzip: .../vuoto.txt: unknown suffix -- ignored` twice in
  `log_error_no_check.txt`, so its error log was never empty although nothing had failed. The
  pipeline's last step gunzips the annotation files back beside their `.gz`; it compared each
  path with the bare name of the empty placeholder, `vuoto.txt`, which a path never equals, and so
  gunzipped the placeholder too. It now compares the basename, as the annotation step already
  does. The noise came after the last stage check, so no run failed because of it, and an
  annotated search still gets its `.bed` back beside the `.gz`. Present since 2.2.0. Covered by
  `PostProcess/test_index_resolution.py`.

- **`scorer-env create` failed whenever conda was the env manager, so a Bioconda or source install
  could not run a search.** The CRISPR-Bulge env was created with
  `conda create -y -n cbulge python=3.10 -c conda-forge tensorflow-cpu=2.13 …`. conda parses the
  package specs as one positional argument, so the specs after `-c` were rejected as "unrecognized
  arguments" (conda 25.3 and 26.9 alike; mamba and micromamba accept either order). conda is the
  manager whenever the env was activated with `conda activate` (it sets `CONDA_EXE`), which covers a
  Bioconda install and `install_from_source.sh`: the scorer env was never created, and every
  `complete-search` then refused to start (or ran CFD-only under `CRISPRME_SKIP_SCORER_ENV=1`; a
  search started from the web interface ran CFD-only). The command now puts
  every option before the package specs. The Docker image builds the env with micromamba and was not
  affected. Found by installing `crisprme` 2.8.0 from Bioconda the way a new user would (fresh
  Miniforge, conda 26.9.4); with the fix, `scorer-env create`, its compute self-test and real
  searches all pass.
- **An interrupted or failed `build-index-only` no longer leaves a partial index or enrichment that
  later runs use.** Every later run, `build-index-only` and `complete-search` alike, takes an index
  directory or an enriched genome that is there for a finished one. `build-index-only` ran the engine
  straight into `genome_library/<PAM>_<N>_<genome>[+<vcf>[_INDELS]]`, and moved the enriched genome
  into place before the rest of the enrichment, so a build that ended early (Ctrl-C, an OOM kill, a
  container stop, an engine error) left a partial one that every later search used: a reference
  build killed after `chr1` was searched without `chr2`, with fewer off-targets and no error, and a
  run killed while it compressed the dictionaries left them half compressed beside a finished-looking
  enriched genome. Each index is now built by the same command in a hidden directory of
  `genome_library` and renamed into place once the command has succeeded. A rename within one
  directory never crosses a mount point, so a `genome_library` mounted on its own (`docker -v`,
  `apptainer --bind`) works as before, and the index takes `genome_library`'s setgid group and
  default ACL, as one built in place does. The enrichment is staged the same way: its dictionaries
  are compressed and its fake-indel genome gets its SNP codes (see below) before anything moves, and
  each set of dictionaries is put together whole in a hidden directory of `Dictionaries` (with
  `Dictionaries` mounted on its own, that copies them); then the fake-indel genomes, the enriched
  genome and the dictionaries are renamed into place, the indel logs last, in moments, a Ctrl-C,
  SIGTERM or SIGHUP meanwhile waiting for the last rename. The enriched genome goes in marked
  unfinished (a hidden `.building` in it) until the rest is in place: `build-index-only` does not
  take a marked one for finished, and a search refuses it and needs both sets of dictionaries, so
  a run that ends before then, even by a SIGKILL between two renames, leaves nothing either uses: a
  search refuses the dataset up front, and the next `build-index-only` enriches again. (The
  dictionaries alone used to let a search start, which enriched the genome itself, failed on the
  fake-indel genomes in its way and left its own dictionaries, uncompressed, which later runs kept.)
  A compression that fails now fails the build and puts nothing in place: `pigz`'s exit status was
  ignored, and a Python gzip (used without `pigz`) that failed ended the run with a traceback, the
  enriched genome already in place. An index or an enrichment that another run finished meanwhile
  is kept, with a line on stdout. Ctrl-C, SIGTERM and SIGHUP still end the run by that signal, once
  it has removed its build directories; a second one meanwhile (Ctrl-C pressed twice) waits for
  that. On success the files, their contents (the `.gz` files included), permissions, sidecars,
  stdout lines and exit status are as before.
- **`build-index-only` stops while a search holds the build lock of what it uses or builds.**
  `complete-search` holds `<output>.lock` while it enriches a genome or builds an index, and never
  uses an output whose lock is there. `build-index-only` looked at no lock: started while a search
  built the variant index, it took the half-written index for present and exited 0; started while a
  search enriched the genome, it moved its own enrichment into the places the search was writing.
  Now, while such a lock sits beside the reference, variant or INDELS index or the enriched genome
  that it would use or build, it neither uses nor builds that output: it ends with an ERROR on stderr
  and exit status 1, which names the lock and its owner and says what to do: wait for that run to
  finish, or, if no run is building it, remove the lock and what it guards and run `build-index-only`
  again (not `complete-search`: an enrichment it makes as it takes a dead run's lock over has no SNP
  codes on its fake-indel genome). In the web Settings page the build then shows as failed, with
  that ERROR. The locks are checked before anything is built, before each step, and just before a
  finished build or enrichment goes into place. With no lock there nothing changes, and
  `build-index-only` takes no lock of its own.
- **A chromosome whose INDELS index fails to build now fails the build.** `pool_index_indels.py`
  ignored each chromosome's `index-genome` exit status, so a chromosome that failed (a `buildTST`
  error, an OOM kill) left a partial `_INDELS` index, which `build-index-only` took for built. It now
  prints `Indexing failed for INDELs in <chromosomes>` on stdout and exits 1, and `build-index-only`
  puts no index in place. The search ignores this status, as it goes by the engine's stderr, and is
  unchanged.
- **`build-index-only` checks `--vcf` before it builds the reference index.** A `--vcf` that names no
  dataset, or a listing that names more than one, failed only once the reference index had been
  built; it now fails first, with the same message. A valid `--vcf` builds what it built before.
- **The SNP overlay can no longer leave a fake-indel FASTA cut short** (since 2.5.0). Before it indexed
  the fake-indel genome, `build-index-only` overlaid the SNP codes onto each
  `Genomes/<genome>+<vcf>_INDELS/fake_<vcf>_<chr>/fake<chr>.fa`, rewriting it in place. A run stopped
  in that write left the file empty or cut short, and the next run indexed it as a whole one (an empty
  one as `No indels on <chr>`), so the INDELS index had no indel target past the cut, with no error;
  a write that failed (a full disk) was a WARNING, and the same run indexed what was left. The
  fake-indel genome of an enrichment the run makes is now overlaid before it goes into place (next
  entry); one already in place (a `build-inputs` kit, a run of an earlier release) is still overlaid
  in place, now as the run begins. Either way each FASTA is written in a hidden directory beside
  the original and renamed over it, with the same contents, mode and owner (one in place none of
  whose bases changes, as on a dataset this release enriched, is left as it is), and an overlay
  that fails fails the build with an ERROR: nothing of an enrichment the run makes goes into
  place, and no INDELS index is built. A FASTA that an earlier release cut short is not detected:
  if a `build-index-only` run was stopped while it overlaid, remove
  `genome_library/<PAM>_<N>_<genome>+<vcf>_INDELS`, `Genomes/<genome>+<vcf>` and
  `Genomes/<genome>+<vcf>_INDELS`, then run `build-index-only` again, which enriches again, and do
  not search with that dataset until it has finished.
- **A `build-index-only --vcf` run stopped after the enrichment no longer leaves the INDELS index blind
  to the SNPs beside an indel** (since 2.5.0). `build-index-only` added the SNP codes to the
  fake-indel genome only just before it indexed it, after the tier emission, the indel genotype store
  and the variant index, most of a long build. A run stopped in between (killed, or its variant index
  failing) left the fake-indel genome in place without them, with the dictionaries that let a
  `complete-search` start. That search built the missing INDELS index from it (a search adds no SNP
  codes), and every later `build-index-only` printed `Indels index already present` and kept that
  index: off-targets that need both an indel and a nearby SNP were missing or scored too low, with no
  error. A search that built the INDELS index while `build-index-only` built the variant index made
  the same one. With the real engine, a toy site that needs an insertion and an SNP 5 bp from it on
  one haplotype came out, after a kill while the variant index was built, with 4 mismatches and 1
  bulge, CFD 0.197 and one of its two rsIDs, instead of 3 and 1, CFD 0.281 and both, and was lost at
  `--mm 3`. The SNP codes now go onto the fake-indel genome in the enrichment's hidden build
  directory, before any of the enrichment is in place, so an INDELS index a search builds from it is
  the one `build-index-only` builds. An enrichment already in place without them (a kit, a run of an
  earlier release, a search's own) got them only at that point too, so a run stopped before it left
  the same: it now gets them as the run begins, whenever its INDELS index is still to be built.
  From just before the first FASTA that changes until the overlay ends, the fake-indel genome is
  marked unfinished, as the tiers are (next entry), and a search that would build an INDELS index
  from it (the variant index it searches has none yet) refuses it until a `build-index-only` run
  has finished the codes. `complete-search` refuses it before it starts, unless the dataset has
  another variant index that serves the search with its INDELS index in place: the search then
  goes on, and if the variant index it picks has no INDELS index, it fails as it comes to build
  one, before it builds anything (`CRISPRme run failed`, with that ERROR in its `log_error.txt`),
  as a search launched from the web does (next entry). A search whose INDELS index is in place
  does not read that genome, and the mark does not hold it up. A fake-indel genome none of whose
  FASTAs changes, as when a second PAM or bulge budget is built on a dataset this release
  enriched, is neither marked nor rewritten. If a search built, from that genome meanwhile, the
  INDELS index of the PAM and bulge budget that the `build-index-only` run builds (one that got
  past its check of the mark before the run set it), that index is removed once the overlay ends,
  and built again; that search's own results come from it, with exit status 0, so run such a
  search again once the `build-index-only` run has finished. One that a search built while the
  overlay changed no FASTA, with no mark there, came from the FASTAs the run indexes, and is kept
  (`Indels index already present`). An INDELS index of another PAM or bulge budget that a search
  built that way is not removed: remove it (`genome_library/<PAM>_<N>_<genome>+<vcf>_INDELS`) once
  that run has finished, and the next search or `build-index-only` run with that PAM and budget
  builds it again. With `CRISPRME_INDEL_SNP=0`, which puts no SNP code on, `build-index-only` does
  not build an INDELS index from a fake-indel genome that a stopped run left marked: it stops with
  an ERROR saying to run it again with the overlay on (the default). On success the files, their
  contents, stdout lines (the overlay's still print just before the INDELS index is built) and
  exit status are as before, but for a re-run on a fake-indel genome that carries its codes
  already: its overlay changes no base and rewrites none of its FASTAs, and where its lines said
  `0 SNP overlays` and `0 flank bases IUPAC-coded`, as if it had found nothing, they now say how
  many bases were coded already.  If, with an earlier release, a `build-index-only --vcf` run
  stopped after its enrichment and a `complete-search` with that dataset ran before
  `build-index-only` was run again to the end, or a search built the dataset's INDELS index while
  `build-index-only` ran, remove `genome_library/<PAM>_<N>_<genome>+<vcf>_INDELS` and run
  `build-index-only` again: it first adds the codes to the fake-indel genome in place, then builds
  the INDELS index anew.
- **A `build-index-only --vcf` run stopped while it writes the dict-less tiers or the indel genotype
  store no longer leaves a part of them that searches use as the whole.** Once its enrichment is in
  place, `build-index-only` writes the dict-less tiers (`Dictionaries/registry_<vcf>/` and
  `genotypes_<vcf>/`) and the phased indel genotype store (`Dictionaries/indel_genotypes_<vcf>/`)
  there chromosome by chromosome, and a search reads them chromosome by chromosome. A run stopped
  in between (the tiers take about 150-180 GB of RAM a chromosome at scale, so an OOM kill is
  likely there) left the chromosomes written so far, and the next `complete-search` ran with them,
  exit status 0 and no warning, falling back to the dictionaries for the other chromosomes: there
  it reported no SNP+indel co-occurrence, and other columns differed. With the real engine, after a
  kill with one chromosome's tiers still to write, a toy site there that needs an insertion and an
  SNP was reported only by an alignment one base over, with 4 mismatches and 2 bulges, CFD 0.101
  and one of its two rsIDs, instead of 3 and 1, CFD 0.281 and both, and another site's best
  CRISPR-Bulge alignment came out from the reference, score 0.399, instead of from its variant,
  score 1.0 with its rsID and carriers. A run stopped once its enrichment was in place, before it
  began on them, left the same enrichment without them, which a search took for one built without
  `--samplesID`. Each of them is now marked unfinished (a hidden `.building` directory in it,
  holding the run's owner record) from before a fresh enrichment goes into place until it is
  written, and every search ends with an ERROR while the mark is there. `complete-search` says, for
  a run that has stopped, to run `build-index-only` again, which resumes them and removes the mark,
  and for a run still writing them, to wait for it. A search launched from the web runs the
  pipeline script itself, past those checks, and still used them as whole: it now fails with an
  ERROR in its `log_error.txt` that names the unfinished part and says to let that run finish or run
  `build-index-only` again to its end (for the tiers, with their `--samplesID`, or built again in
  the web Settings page) or, for the tiers and the indel genotype store, to remove them to search
  without them, and the results page shows it. The same goes for the enriched genome marked
  unfinished, and for the fake-indel genome marked unfinished (above) when the search would build
  its INDELS index from it. `complete-search` names each marked part by its real path, the one a
  symlink there points to. `publish-index` refuses such an index too. On success the files, their
  contents, stdout lines and exit status are as before. A chromosome whose tiers or indel
  genotypes fail to be written is still skipped with a WARNING, but the mark now stays, as a line
  after the step's summary says, since a search would take the part written for the whole: run
  `build-index-only` again once the cause is fixed, which writes the rest, or remove them to
  search without them. That run still builds the indexes, but now fails at its end with an ERROR
  (exit status 1) that says so, as does a run that ends with a part of the dataset that another
  run marked unfinished, such as the tiers that a run with `--samplesID` was stopped writing,
  which a run without it (as a build from the web Settings page was before this release) does not
  write: it exited 0, which the Settings page showed as done, while every search of the dataset
  was refused. A full disk or quota, an I/O error or no memory left there, which every chromosome
  after would hit too, ends the run with an ERROR, the mark kept: it was a WARNING, the step took
  its mark away, and once space was freed a search used the part as whole (with the real engine, a
  run that filled the disk in the indel genotype store failed later, at the variant index, and the
  next `complete-search` exited 0 with that store on one or two of its three chromosomes, a site
  losing one of its two rsIDs). So does a `.done` marker the disk could not take beside a whole
  indel genotype store, which was left empty and taken for done for good. Downloaded indexes carry
  no mark. A part that a run of an earlier release left has no mark and is not detected: if such a
  run was stopped while it emitted the tiers or the indel genotype store, run `build-index-only`
  again to its end before you search with that dataset.
- **The build directories of killed runs are reclaimed.** A SIGKILL (an OOM kill, a container stop)
  leaves the build directory, holding a partial index or enrichment as large as the finished one,
  which nothing read or removed. Each build directory now holds an owner record (host, PID namespace,
  PID and start time, as a search's build lock does), and each `build-index-only` run first removes
  those whose owner is gone on this host and PID namespace (dead, a zombie, or its PID now another
  process's), with a line on stdout for each, whatever it goes on to build: after a kill, the next run
  is often a `complete-search`, which builds the missing index or enriches the genome itself. The SNP
  overlay's hidden directories beside the fake-indel FASTAs of the run's dataset hold an owner record
  too, and are removed the same way. One whose owner is running or stopped, or has no record, is left
  alone, as is any directory `build-index-only` did not make. One made in another PID namespace or on
  another host, whose owner cannot be checked from here (a web container's own, once it restarted),
  is left too, with a line on stdout that says how to remove it. The enrichment's directory,
  `Genomes/run_*` before, which the web genome list showed as a genome, is now hidden and reclaimed
  the same way, as is the one in `Dictionaries` that its dictionaries are put together in; the
  search's own `Genomes/run_*` directories are untouched.
- **A full disk, inode table or file-count quota while `build-index-only` builds an index no longer
  leaves that index in place, cut short or short of contigs or of their parts.** `buildTST`
  (CRISPRitz 2.9.1 and earlier) does not check its writes, so on a full disk it left a `.bin` empty
  or cut short and still exited 0. `build-index-only` put that index in place (`Index built`,
  `Variant index ready`) and, when the rest of the run fitted, exited 0 with empty stderr; every
  later run printed `already present` and kept it, and every search failed on it (`is not a valid
  CRISPRitz index (.bin) file (numLeaves=65535)`, `invalid TST node count (numNodes=0)`, or a crash)
  until its directory was removed by hand. Before an index goes into place, each `.bin` the engine
  wrote is now checked against what it records of itself (its number of targets, of tree nodes, and
  the target its tree ends with), the INDELS index's chromosome by chromosome; one that is not whole
  ends the run with an ERROR that names it and says the disk may be full, nothing goes into place,
  and the next run, once there is room, builds it again. A whole index goes into place as before;
  the check reads each `.bin`'s targets, about half a second for every 5 million (one `.bin`), so a
  few minutes for a genome-wide index. An index that a run of an earlier release put in place cut
  short is not detected: if a search fails on an index with one of the messages above, remove its
  directory and run `build-index-only` again. Nor does `buildTST` check that a `.bin` opened: with
  the disk's inode table or a file-count quota full (as on many HPC file systems), it made no `.bin`
  for what it had left to save, the contigs after the one it was on and that contig's later parts
  (it saves a contig's targets 5 million a `.bin`, each hg38 autosome in several), wrote nothing for
  them and exited 0, every `.bin` there whole, so that index went into place and every search lacked
  the off-targets left out, with no error (with the real engine, a ten-contig genome built with a
  few inodes free went into place with 0 to 9 of its 10 `.bin`, and a search found a site that is on
  every contig on 3, 6 or 9 of them; a genome whose last contig takes two `.bin` went into place
  with the first one, and a search lost the site in the second). Once the engine has ended,
  `build-index-only` now reads each contig left without a `.bin` for a target by `buildTST`'s own
  rule (its PAM on either strand, the window inside the contig, no N in it outside the PAM), checks
  that each other contig has its parts from 1 to the last one's number, and, where that last part
  holds 5 million targets, as each part but the last does, counts the contig's targets by the same
  rule. A contig with no `.bin` that holds a target, one that lacks a part, or one that holds more
  targets than its parts ends the run with an ERROR that names it, nothing goes into place, and the
  next run, once there is room, builds it again. Only the FASTAs of contigs without a `.bin` or with
  a full last part are read whole, up to the first that fails. Where it cannot read such a contig as
  `buildTST` does (a byte that is no IUPAC base, CRLF line ends), it makes and removes a file in
  each directory of the index, and a disk or quota that cannot take it fails the build the same way;
  with room left, such a contig is not told from a whole one. A contig with no target gets no `.bin`
  and its index goes into place, as before, as does a whole index whose build left the inode table
  full. The indexes a search builds itself, on demand, are not checked, and CRISPRitz's own writes
  are still unchecked.
- **A full disk or a kill no longer leaves a samplesID list cut short for good.** A merged-panel
  `build-index-only` (two or more datasets) ends by copying each dataset's samplesID list to
  `samplesIDs/<genome>_<dataset>.samplesID.txt` and writing their union,
  `samplesIDs/<vcf>.samplesID.txt`, which `download --what index` and a search launched from the web
  also write when it is missing. Each was written in place, and every later run keeps one that is
  there: one that a full disk or a kill cut short was kept for good, and every later search of that
  dataset read it as the whole list, with no error, `build-index-only` exiting 0. Each is now
  written to a hidden file beside it and renamed into place, whole or not at all, and a full disk or
  quota, an I/O error or no memory left as `build-index-only` writes them ends the run with an
  ERROR, for the next run to write them; any other failure there is still a WARNING. On success the
  files and their contents are as before. A list that a run of an earlier release cut short is not
  detected: if one stopped or failed as it wrote them, remove the lists it wrote and run
  `build-index-only` again.

- **A source install read SNP dictionaries about 45 times slower than the Docker image.**
  `environment.yml` installed `ijson` without `yajl` and `cffi`, so ijson fell back to its
  pure-Python parser where the image uses its C backend (`yajl2_cffi`). The dictionary-based variant
  post-analysis (complete-test's benchmark mode, a search on an index built from your own VCFs) and
  `build-index-only`'s Tier-0 registry compile stream those dictionaries: one pass over chr22's
  1.55 GB dictionary took 189 s instead of 4 s, and the chr22 benchmark's SNP post-analysis about
  200 s instead of 5 to 17 s. `environment.yml` now lists `yajl` and `cffi` beside `ijson`, as the
  Dockerfile does; a linux-64 solve of it adds exactly `yajl`, `cffi` and `pycparser`. Results were
  identical either way, and a search on a shipped prebuilt index reads no such dictionary. A
  Bioconda install lacks the two packages too until its recipe adds them.

- **A search with no samples no longer writes into the install's empty `vuoto.txt`.**
  `complete-search` without `--samplesID` (a reference-only search, or a variant-aware one
  without it) hands the pipeline the shared empty placeholder `PostProcess/vuoto.txt` as its
  samples file. The pipeline added a newline to it as it started and removed it only at the
  very end, so every such run that ended earlier left one more newline in it for good: a
  search that found no off-targets, one that failed, or one stopped with Ctrl-C (measured
  through the CLI: 0 bytes, then 4 after one failed run and three with no hits). A
  personal-assembly search (`assembly-search`, which the web interface's Personal-assembly
  tab runs) does a reference-only search per haplotype with the placeholder, so it was
  affected the same way: 2 bytes after one that found nothing. Only a search from the web
  search form uses a samples file of its own, and never touched the placeholder. This
  happened on every install the run could write to: Docker (as root), source installs, and
  Bioconda, where the file is a hard link into the conda package cache, so the stray bytes
  also reached any env later created from that cache. A read-only install was never written.
  No result changed. The pipeline skips blank lines in a samples file. Where the same file
  stands in for a missing `--annotation`, it is recognised by its name; for a missing
  `--gene_annotation`, its copy goes through `sort-bed`, which drops blank lines. So a search
  run with stray newlines in the placeholder reports what it reports with the file empty.
  Reference-only and variant-aware searches without `--samplesID` report exactly what they
  reported before (every result file compared; the only differences are those between any
  two runs: the plot PDFs' creation dates, the logs' dates, timings, chromosome order and
  free memory, archive timestamps, and the report's dates and plot element ids). The
  pipeline now leaves the placeholder alone. It tells the placeholder apart as that very
  file, not by its name, so a `--samplesID` list of your own that is also called `vuoto.txt`
  is read as before. An install that already has the extra newlines needs nothing; to empty
  the file anyway, run `: > "$CONDA_PREFIX/opt/crisprme/PostProcess/vuoto.txt"`. Present in
  2.8.0 too. Covered by `PostProcess/test_index_resolution.py`.
- **`scorer-env check` no longer lists `pkg_resources=?`.** `pkg_resources` has no version of
  its own, so a healthy scorer env showed `pkg_resources=?`, which read like a missing
  package. It now shows the version of setuptools, which ships it (for example
  `pkg_resources=80.10.2 (setuptools)`; CRISPR-Bulge needs setuptools below 81 for it), or
  `ok` where no version can be read. The same value goes to `Annotations/.scorer_env.json`.
  The status, the other versions and the compute self-test are unchanged. Covered by
  `PostProcess/test_scorer_env.py`.
- **`validate-test` no longer prints pandas `FutureWarning`s, and runs under pandas 3.** Each
  benchmark it compared printed `FutureWarning: Series.__getitem__ treating keys as positions
  is deprecated` (two in the documented chr22 self-test): the brute-force reference's columns
  were read by position from rows labelled by column name. pandas 3 removes that fallback, and
  there `validate-test` stopped with `KeyError: 0`; the shipped environments keep pandas below
  3, so a released install saw only the warnings. The columns are now read by position
  explicitly. The comparison, its report and its exit code are unchanged. Covered by
  `PostProcess/test_validate_test.py`.
- **A source install no longer leaves an untracked `Annotations/` folder in the checkout.**
  `install_from_source.sh` runs `scorer-env create` and `scorer-env check` in the checkout,
  and they save the scorer env's state to `Annotations/.scorer_env.json` there. The
  checkout's `.gitignore` covered the other data folders a search creates in the folder it
  runs in (`Genomes/`, `Results/`, `Dictionaries/`, `VCFs/`, `PAMs/`, `samplesIDs/`), but not
  `Annotations/`, so `git status` showed it after every install. It is now ignored (the
  top-level one only: `test/data/Annotations/` holds tracked test files). Nothing to do; the
  file is a diagnostic record. Covered by `PostProcess/test_install_from_source.py`.
- **The unit tests pass inside the shipped image.** The build-lock tests in
  `test_index_resolution.py` listed processes with `ps`, which the image does not have (no
  procps): run there, the module ended with 44 errors and 6 failures. They now read `/proc`,
  as the pipeline's own lock code does (`ps` only where there is no `/proc`), and pass in the
  image as on CI. `test_crispr_bulge_fidelity.py` changed to a developer's folder as it was
  imported, so `python -m unittest test_crispr_bulge_fidelity` failed everywhere. It now skips,
  saying why, where TensorFlow or its dataset is absent, and in the cbulge env with the
  dataset it runs the fidelity check as before (exit 0 on a match); its docstring says how to
  fetch the one dataset file it needs. Searches are not affected.

- **The report of a reference-only search described a variant search.** A search with no variant
  dataset (no `--vcf`, or "Reference only" on the web form) got a shareable report that gave the
  reference index as its variant dataset (`Variant dataset(s): NGG_2_hg38`; `reference only` for a
  search with no bulges), printed the population-level analysis note with its advice to re-run with
  `--per-sample`, an allele-frequency basis "over the merged NGG_2_hg38 panel" and the criteria of a
  variant search, and, from the one variant registry a default install has, that panel's size and
  "The database contributes N SNPs and M indels, all searched." The MAF notes under the tables named
  the same "merged NGG_2_hg38 union panel", and `data/run_manifest.json`, the IND traceability
  record, carried the index name in `variant_datasets` and the registry's counts in `database`. Such
  a report now says `none (reference genome only)` in the header and in the inputs card, whose only
  other row is the search criteria against the reference genome; the MAF notes say that every MAF is
  blank because no variant dataset was searched; and the manifest has `variant_datasets` and
  `database` null. A search is taken as reference-only when its `.Params.txt` records
  `Ref_comp False`, which the command line and the web both write exactly then (for a folder
  without that key: when neither the results file name nor `Genome_idx` names a dataset), and never
  when a row is variant-created. Affected: every reference-only search, from the command line, from
  the web, and the per-haplotype searches of `assembly-search`, whose reports the combined report
  bundles. The text dates from 2.4.0; 2.7.10 to 2.8.0 built no report for these searches at all, so
  2.8.1 would have been the first release to show it again. To correct a report built earlier,
  rebuild it with `crisprme.py generate-report --result-dir Results/<job>`. Search results are
  unchanged, and the report of a variant search is byte-identical. Covered by
  `PostProcess/test_generate_report.py`.

- **A multi-guide report garbled its variant dataset, and a report could take another dataset's
  registry.** A search with more than one guide names its results
  `Multiple_spacers+<PAM>_<genome>+<dataset>_<mm>+<bulges>_integrated_results.tsv`, and the report
  split that name at the `_` inside `Multiple_spacers`, so the dataset read `NGG+hg38+hg38+1000G`
  instead of `1000G` in the header, the inputs card, the MAF notes and `run_manifest.json`. That
  label matched no variant registry, so the panel size and variant counts were right only while a
  single registry was installed; with more, the report dropped the SNP and indel counts and the
  manifest's `database`, and counted the panel over every installed samplesID file
  (`3,048 individuals (1000G n=2,548, hgdpx n=500)` for a search of a 2,548-sample 1000G panel).
  Separately, the registry was the first whose name held every dataset token, so a search of
  `hg38_hgdpx` installed beside a merged `hg38_1000G_hgdpx` was given the merged panel's size and
  counts (3,048 individuals and 31,130 SNPs instead of 500 and 4,624). The report now reads the
  multi-guide name as it reads a single-guide one, and takes the search's own registry,
  `Dictionaries/registry_<dataset folder>`, before any match by name. Affected: every multi-guide
  variant search (the label), and searches on an install with more than one registry (the counts).
  Present since 2.4.0. To correct a report built earlier, rebuild it with
  `crisprme.py generate-report --result-dir Results/<job>`. Search results are unchanged, and the
  report of a single-guide search is byte-identical unless it had taken another dataset's registry.
  Covered by `PostProcess/test_generate_report.py`.

- **A failed `complete-test` now ends with one line, which names an error log only where one was
  written.** It ended with `crisprme.py`'s own `OSError` traceback, which pointed to
  `Results/crisprme-test-out/log_error.txt`: a search refused before it starts writes no log there,
  and the benchmark mode writes one for each benchmark, in `Results/crisprme-test-out_<name>`. It
  now ends with one line naming each error log, not empty, that this run's searches wrote
  (`complete-test` refuses to start while a folder of an earlier run of its mode is there, and names
  only that mode's: `Results/crisprme-test-out_<name>` in the benchmark mode,
  `Results/crisprme-test-out` in the smoke), or else saying to see the messages above, and exits 1,
  as before. Covered by `PostProcess/test_complete_test.py`.
- **`targets-scoring --index-path` refuses a dict-less registry that `build-index-only` has not
  finished writing.** The carrier overlay read `Dictionaries/registry_<vcf>` as it found it, also
  while a `build-index-only` run was writing it chromosome by chromosome, or after one had stopped
  partway, and for each chromosome not written yet it reported 0 overlapping variants, with no
  warning. It now refuses a registry marked unfinished (see the dict-less tiers entry), as
  `complete-search` and `publish-index` do: it stops with a one-line `Error:` saying to let that run
  finish, or to run `build-index-only` again to its end with its `--samplesID`. A registry that a
  run of an earlier release left partway carries no mark and is not detected. A missing registry is
  now also reported in one line instead of a traceback. Output for a finished registry is
  unchanged. Covered by `PostProcess/test_targets_scoring.py`.

- **A personal-assembly search with bulges searched the maternal haplotype with the paternal
  haplotype's index, and a second individual with the first one's.** `assembly-search` runs one
  `complete-search` per haplotype, and `complete-search` names a genome, and the index it builds or
  reuses (`genome_library/<PAM>_<N>_<name>`), after the genome folder's name. A bundle assembly
  (fetched from HPRC, or imported in Settings) keeps each haplotype in
  `Assemblies/<individual>/<haplotype>/genome`, so every haplotype of every individual was searched
  as `genome`: the paternal search built `NRG_2_genome`, the maternal search logged `Reference index
  present (NRG_2_genome)` and searched the paternal sequence, and the reconciliation then reported
  each site as found on both haplotypes. Haplotype-private off-targets were missed without a
  warning. Two `--genome-paternal` / `--genome-maternal` folders with the same name collided the
  same way. Reproduced with the real CLI on a synthetic bundle (4 mismatches + 1 DNA + 1 RNA bulge,
  the web default): the two haplotypes' result files were byte-identical, and at chr1:35000 the
  maternal results showed the paternal 2-mismatch protospacer instead of the maternal 4-mismatch
  one; a second individual whose paternal haplotype carries that 4-mismatch sequence also got the
  2-mismatch one. Each haplotype is now searched through a link named after it and its folder,
  `haplotype_genomes/<key>/<individual>_<haplotype>_<hash>` in the working directory, where `<hash>`
  is 8 hex digits of the folder's path, so it builds and reuses its own index
  (`NRG_2_HG01255_paternal_5aeb0fc6`, `NRG_2_HG01255_maternal_067bdb25`); a genome folder that is
  not in a bundle is named after the folder plus the same hash. The hash keeps these names apart
  from every genome in `Genomes/`: a bundle search never takes the index of a
  `Genomes/<individual>_<haplotype>` folder of the same individual (the layout before 2.6.0, or a
  custom upload), a search of that folder never takes the bundle's, and two bundles whose folder
  names differ only in characters a file name cannot keep (`HG.002`, `HG_002`) get an index each.
  The per-haplotype result files carry that name too
  (`<guide>+NRG_HG01255_paternal_5aeb0fc6+__4+2_integrated_results.tsv` instead of
  `<guide>+NRG_genome+__4+2_integrated_results.tsv`). Each index a haplotype search builds records
  the genome folder it was built from and the names, sizes and modification times of that folder's
  FASTA files (`.genome_source`, which CRISPRitz does not read), and a later search of that
  haplotype rebuilds the index when they have changed: a FASTA file added, removed, resized or
  modified at another time, as when an individual is deleted and imported again with other files. A
  FASTA file replaced by other content of the same size and modification time is not noticed, nor is
  a change made after a search that was killed before it ended (its container stopped, say): the
  record is written when the search ends, and an index without one is used as it is, as an index of
  a legacy `Genomes/<name>` folder built by an earlier CRISPRme, or downloaded, is used as before. A
  haplotype result written by the colliding search is not reused by a later run with the same
  `--output`: it is searched again. With the fix the paternal results are unchanged byte for byte
  apart from the genome's name (in file names, `.Params.txt`, `.command_line.txt` and the
  haplotype's own report: its `report.html`, `data/Params.txt` and `data/run_manifest.json`, also
  bundled in the combined report), the maternal haplotype reports its own sites, and a legacy
  `Genomes/<name>` pair (the layout before 2.6.0) runs exactly as before. Each haplotype's index is
  the size of a reference index; Settings > Delete > Personal assembly removes the individual's
  haplotype indexes and links with its folder, and its confirmation names those indexes and counts
  their size. **Affected:** every `assembly-search` with
  bulges on a bundle assembly since 2.6.0, from the web or the CLI. The haplotype whose search built
  the shared index (usually the first paternal haplotype searched) has correct results; every other
  haplotype searched with that index does not. **What to do:** run those searches again, and delete
  the index `genome_library/<PAM>_<N>_genome` they left (e.g. `NRG_2_genome`: Settings > Delete >
  `Index: NRG_2_genome`). `assembly-search` no longer uses it, but a `complete-search` with bulges
  of a folder named `genome` still finds it by that name: such a search of one haplotype of a bundle
  is refused while it is there (see below), and a search of any other folder named `genome` takes
  it. Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **A search without bulges of a genome folder outside `Genomes/` came back empty, or scanned
  another genome.** The 0-bulge search reads the genome's FASTA files directly, and read them from
  `Genomes/<name of the --genome folder>/` instead of the folder it was given. Without such a folder
  the search engine reported `ERROR! /DATA/Genomes/<name>/ is not a directory.` but exited 0, and
  the search ended with "The search completed successfully; the result set is empty". With one, that
  folder was scanned in place of the given one (a `--genome other/hg38` whose chr1 carries a
  2-mismatch site at chr1:35000 reported the 4-mismatch protospacer of `Genomes/hg38` there). On the
  command line this hit `complete-search --genome <folder outside Genomes/>` with `--bDNA 0 --bRNA
  0`, and the same search without bulge flags when the library has no index of that genome, since
  the bulges then default to 0 (`complete-search --genome /data/mygenome --guide ... --pam ... --mm
  4`). It also hit every personal-assembly search without bulges whose haplotypes are kept outside
  `Genomes/`, as every bundle's are (`Assemblies/<individual>/<haplotype>/genome`): both haplotypes
  came back empty, and the combined report then failed on the empty set (`TypeError`, see below), so
  `assembly-search` exited 1; `--bDNA` and `--bRNA` are optional and default to 0, so this was the
  documented minimal command (`assembly-search --assembly-individual <name> --guide ... --pam ...
  --mm ...`). The search now scans the folder it is given: a copy of `Genomes/hg38` outside
  `Genomes/` reports the same 9 sites as `Genomes/hg38`, and on the synthetic bundle each haplotype
  reports its 9 sites. A search of a genome in `Genomes/`, which includes every search from the
  web's Reference genome tab, scans the same folder as before; reference and variant search outputs
  were compared byte for byte, with and without bulges. A search of such a folder with bulges takes
  the index of its name, and is now refused when that index, or a folder of that name in `Genomes/`,
  is another folder's (next entry). **Affected:** 0-bulge `complete-search` runs of a genome folder
  outside `Genomes/` from the command line, and 0-bulge personal-assembly searches of haplotypes
  outside `Genomes/` (every bundle assembly) from the CLI or the web. **What to do:** run them
  again. Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **A search with bulges of a genome folder outside `Genomes/` could search another folder's
  sequence.** `complete-search` takes a genome's index (`genome_library/<PAM>_<N>_<name>`) and its
  variant genomes (`Genomes/<name>+<dataset>`) by the genome folder's name alone, whatever folder
  they were built from. With bulges, `--genome /data/projB/ref` took the index a search of
  `/data/projA/ref` had built and reported projA's sites (at chr1:35000 of the synthetic bundle,
  projA's 2-mismatch protospacer instead of projB's own 4-mismatch one), and `--genome other/hg38`
  took the index of `Genomes/hg38` and reported its sites, as the same command without bulges did by
  scanning `Genomes/hg38` itself (previous entry). Given no `--bDNA`/`--bRNA`, that search takes 1 +
  1 bulges when `Genomes/hg38` is there, so the plain command was hit too. The other way round, a
  search of `Genomes/<name>` took the index that a search of a folder of that name outside
  `Genomes/` had built. `complete-search` now refuses a search with bulges, or with `--vcf`, of a
  folder outside `Genomes/` whose name a folder in `Genomes/` has, and of any genome folder whose
  name an index recorded from another folder carries, with a message naming the folder or index in
  the way. The message says how to run the search again: with its `--bDNA`/`--bRNA` (given none, the
  search of a renamed folder, or of one whose index was removed, may take no bulges and miss every
  site that needs one), and, under `--index-path`, without it, since the pipeline builds no index
  there (and so without `--prune-pam`, which needs `--index-path`). An index that
  `complete-search` builds of a folder outside `Genomes/`, and one that `build-index-only` builds
  (the entry on its record, below), records that folder and its FASTA files (`.genome_source`, as
  a personal-assembly haplotype's index does), and is built again when those files change (not
  under `--index-path`, which builds no index and takes it as it is). The record names a folder of
  the machine that built the index, so `publish-index` leaves it out of the archive and `download`
  drops it: a downloaded index records no folder. A search of a genome in `Genomes/` runs exactly
  as before and its index records nothing; an index that records nothing (built by an earlier
  CRISPRme, or downloaded) is taken as before, except by a search of one haplotype of a personal
  assembly (next entry), and so are the indexes of a library given with `--index-path` other than
  the working directory's `genome_library/`. The reference and variant search outputs of
  `Genomes/hg38` were compared byte for byte, with and without bulges. Two cases are not caught:
  two first searches of two such folders that start together (one of them searches the index the
  other builds), and a search from the web's Reference genome tab, which runs the pipeline without
  this check, of a `Genomes/<name>` added after a folder of that name outside `Genomes/` was
  searched with bulges. **Affected:** `complete-search` runs from the command line, with bulges or
  with `--vcf`, of a folder outside `Genomes/` named like a folder in `Genomes/` or like another
  folder searched with bulges in the same working directory, and searches, from the CLI or the
  web, of that `Genomes/` folder made after them. **What to do:** run them again, with a name of
  its own for each folder and with the bulges they ran with (`--bDNA 1 --bRNA 1` for one with
  bulges that gave none). An index built before 2.8.1 records no folder: where folders of one name
  outside `Genomes/` were searched with bulges, remove the indexes of that name (Settings >
  Delete > `Index: <PAM>_<N>_<name>`, or the folder `genome_library/<PAM>_<N>_<name>`), so that
  each search builds its own. Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **A search with bulges of one haplotype of a personal assembly could search another haplotype's
  sequence.** Searched on its own, `complete-search --genome
  Assemblies/<individual>/<haplotype>/genome` names the genome, and its index, after that folder,
  `genome` for every haplotype of every bundle (first entry), so with bulges it took any
  `genome_library/<PAM>_<N>_genome` there: the one an `assembly-search` with bulges had left, or one
  that a search like this one of another haplotype had built. Given no `--bDNA`/`--bRNA`, the search
  takes 1 + 1 bulges when such an index is there, so the plain command was hit too. Reproduced on
  the synthetic bundle after an `assembly-search` of it: the maternal haplotype logged `Reference
  index present (NRG_2_genome)` and reported the paternal 2-mismatch protospacer at chr1:35000
  instead of its own 4-mismatch one. Such a search is now refused before it starts while an index of
  that name that it would take records no genome folder, as one built before 2.8.1 does, or while
  one records another folder (as any search is: previous entry). The message names the index and
  says to search the individual with `assembly-search`, which searches each haplotype on an index of
  its own, or to remove the index and run the search again, which then builds its own from the
  haplotype's folder. For either it gives the search's `--bDNA`/`--bRNA`: `assembly-search` takes no
  bulges by default, and, given none, the search of the haplotype may take none once the index is
  removed (on the synthetic bundle it then reported 9 sites instead of 17). A search without bulges
  and without `--vcf` is not refused: it scans the haplotype's folder (second entry).
  `assembly-search` and searches of any other folder are not refused this way. **Affected:**
  `complete-search` runs with bulges, from the command line, of one haplotype folder of a bundle, in
  a data folder where another haplotype had been searched with bulges. **What to do:** run them
  again with `assembly-search`, or delete the index (e.g. `NRG_2_genome`) and run them again, giving
  the bulges they ran with (`--bDNA 1 --bRNA 1` for one that gave none; `assembly-search`'s default
  is 0). Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **A genome in `Genomes/` that is a link to a folder of another name failed in the post-analysis.**
  The pipeline resolved the link and named the genome after the link's target in one step and after
  the link in another, so a search of `Genomes/hg38lnk` -> `../shared/GRCh38_copy` stopped with
  `grep: .../crispritz_targets/GRCh38_copy_..._targets.txt: No such file or directory` and `ERROR:
  off-targets post-analysis (reference) failed` (exit 1), with or without bulges. The web runs the
  same pipeline on `Genomes/<name>`, so its searches of such a genome failed the same way. A link
  named like its target (`Genomes/hg38` -> `/shared/genomes/hg38`) was not affected. The genome now
  keeps the name of the folder the search is given (each personal-assembly haplotype is searched
  through such a link, named after the haplotype). The linked genome's results equal those of the
  same sequence in `Genomes/hg38`, apart from the genome's name in the file names. **Affected:**
  every reference search (no `--vcf`) of such a link, from the CLI or the web. **What to do:** run
  them again. A variant-aware search (`--vcf`) of such a link still fails, as before, at the
  enrichment (`mv: cannot stat '.../SNPs_genome/hg38lnk_enriched/'`, then `ERROR: Genome enrichment
  failed on <dataset>`): for it, name the link like its target folder, or put the folder itself in
  `Genomes/`.
- **A personal-assembly search stopped before its combined report when a haplotype had no
  off-target.** When the guide had no off-target on one haplotype (or none there that lifted to
  hg38), or none on either, `assembly-search` wrote the combined table and then failed with
  `TypeError: cannot concatenate object of type '<class 'numpy.float64'>'` (exit 1); on the web the
  job finished without a combined report. The combined table (`<job>_combined_hg38.tsv`) left out
  the columns of a haplotype without off-targets, and the report reads both haplotypes' columns. The
  table now always has both haplotypes' columns, blank for a haplotype without off-targets as on any
  row found on one haplotype only, and the combined report is built (with no off-target on either
  haplotype it says "No off-targets in this run."). A search with off-targets on both haplotypes
  writes the same table and report as before (compared byte for byte, apart from generation times
  and the random ids in the plots). **Affected:** such searches, from the CLI or the web, e.g.
  `--mm 0` with a guide that matches one haplotype only. **What to do:** run them again for the
  combined report. Covered by `PostProcess/test_assembly_reconcile.py`.
- **A search could run on the index of another genome whose name ends in the searched genome's
  name.** The pipeline picks an installed index by the genome's name,
  `genome_library/<PAM>_<N>_<name>`, but the pattern it matched also took
  `<PAM>_<N>_<prefix>_<name>`, the index of another genome: with `NRG_2_mini_hg38` installed, a
  search of `hg38` with bulges used it instead of building `hg38`'s own, and used it ahead of an
  installed `NRG_3_hg38` too, as the smaller bulge budget won; nothing in the output said so. The
  same happened between two individuals of the `Genomes/<individual>_<haplotype>` layout (before
  2.6.0) whose names end alike: reproduced with `assembly-search` of `X_WALK01` first, after which
  both of `WALK01`'s haplotypes logged `Reference index present (NRG_2_X_WALK01_...)` and reported
  `X_WALK01`'s sites. Only an index named for the genome itself is now taken. A library without two
  such names picks the same index as before, and reference and variant search outputs were compared
  byte for byte. **Affected:** searches with bulges, from the CLI or the web, of a genome `<name>`
  while `genome_library/` held an index of a genome named `<prefix>_<name>` (`NRG_2_mini_hg38`
  beside `hg38`; the legacy layout's `X_WALK01_*` beside `WALK01_*`). **What to do:** run them
  again; for `assembly-search`, with a new `--output`, since a completed haplotype result of the
  same `--output` is reused. Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **Two searches that started together on a data folder without `genome_library/` could fail.** The
  pipeline makes `Results/`, `Dictionaries/`, `Genomes/` and `genome_library/` when they are
  missing, after checking for each; two runs that started at the same moment (two web jobs, or two
  `docker run`s) both found `genome_library/` missing, and the second to make it stopped with
  `mkdir: cannot create directory '/DATA/genome_library': File exists` and `ERROR: Genome enrichment
  failed on _` (exit 1). `crisprme.py` makes `Genomes/`, `Results/` and its other folders the same
  way, and could stop with `FileExistsError` there. A folder made meanwhile is now no error.
  **Affected:** searches started together on a data folder without those folders, such as the first
  ones before any index is downloaded or built there, from the CLI or the web. **What to do:** run
  the one that failed again. Covered by `PostProcess/test_assembly_haplotype_genomes.py`.
- **The personal-assembly results header, History and combined report named both haplotypes
  "genome".** The header and History showed `Paternal genome: genome | Maternal genome: genome`, and
  the combined report (`report.html` in `<job>_combined_report.zip`) the same in its Paternal genome
  and Maternal genome rows: the name of the folder every bundle haplotype is kept in, which
  `assembly-search` wrote into the job's `.Params.txt` when it finished (the web form's own label
  was overwritten). All three now show the bundle's assembly name (`assembly_name` in its
  `metadata.json`; for an HPRC fetch, the HPRC assembly name), or `<individual>_<haplotype>` when
  the bundle records none, from the CLI and the web alike; a legacy `Genomes/<name>` folder keeps
  its name. Jobs that already finished keep the label they were written with.
- **Submitting the Personal assembly tab with no individual selected listed six fields the form does
  not show.** The warning listed "paternal genome", "maternal genome", the two chain files and the
  two chromAlias files, which the Individual picker fills. It now says "select an individual on the
  Personal assembly tab" once; any other missing input, such as the guide, is still listed.
- **The Personal assembly tab ignored the "Maximum edits" slider.** The web form never passed it on,
  so an assembly search always allowed mismatches + DNA + RNA bulges in total, whatever the slider
  showed (with the slider at 3 and Advanced options closed, the results header said "Max total
  edits: 6"). The slider now applies as on the Reference genome tab: with Advanced options closed it
  caps the total edits (`assembly-search --max-total-edits`), with them open the per-type caps
  govern. A search left at the defaults (slider 6 = 4 mismatches + 1 + 1 bulges) runs the same
  command as before.

- **The web form sent a search to an earlier job that was not the same search.** A submission
  whose guides and `.Params.txt` matched an earlier job was not run: the earlier job was shown
  instead. `.Params.txt` does not record the analysis mode, the full-report option or which
  annotations are enabled (it names only the assembled `.active.<genome>.bed.gz`), so a
  Population-level request was sent to an earlier per-sample job (and the reverse), a
  full-report request to a slim one, and a search made after the annotations were changed in
  Settings to a job with the old annotations; the job name typed was dropped, and nothing said
  that the search had not run. In the walkthrough, a Population-level request named
  `walk_popmode` opened the earlier job `walk_var_ps_...`, whose `.search_mode` is
  `per-sample`. Each web job now records these, the CRISPRme version and the job name in
  `.reuse_key.json`, and an earlier job is reused only when they match too. The status page of a
  reused job says that the search was not run again, and that submitting it with another job
  name runs it again. An identical resubmission is still reused; a job made before 2.8.1 has no
  record and is never reused. Two smaller faults of the same code are gone: the notification
  email of a reused job linked to the job folder that the reuse deletes, and a submission that
  joined a queued identical search left a job folder that never ran, to which a later identical
  submission could be sent. **Affected:** web searches only; the command line never reuses a
  job. **What to do:** for a web job that may have been answered
  by an earlier one, check its `.search_mode` and report against what you asked for, or submit
  it again with another job name. Covered by `PostProcess/test_web_search_reuse.py`.
- **The "Top 1000 candidate off-targets" plots and the Personal Risk Card "Top 100" plots left out
  every site with 0 or 1 mismatches + bulges**, with nothing on the plot to say so: every
  1-mismatch-or-bulge off-target and every perfect match, the on-target and any variant-created
  perfect match among them, the strongest sites of all. In the walkthrough's variant search the CFD
  plot showed 9 of the 18 sites found (the four perfect matches and the five 1-edit sites, CFD
  0.077 to 1.0, were missing), and sample S1's card plot 1 of its 3 personal targets. They are
  plotted now, the perfect matches marked with a black star and a legend entry, and the caption
  above the plot on the Graphical Reports tab says so. A plot of a single site without a variant is
  drawn too: it failed, and no later plot was drawn, so a search whose only off-target with 2 or
  more mismatches + bulges was a reference one got no top-1000 plots (the error was discarded). The
  card's "Top 100 Private Targets" plot was drawn from the personal targets, so it repeated the
  personal plot; it is drawn from the private ones now (an empty plot for a sample with none).
  **What changes:** the plot images a search writes to its `imgs/` folder
  (`CRISPRme_{CFD,CRISPR_BULGE,fewest}_top_1000_log_for_main_text_<guide>` and
  `CRISPRme_{CFD,CRISPR_BULGE}_top_1000_by_variant_effect_<guide>`, `.png` and `.pdf`), from the
  web and from `complete-search`, as shown on the Graphical Reports tab, on the personal-assembly
  results page and in the combined personal-assembly report; and the Personal Risk Card plots, on
  the web and from `generate-personal-card`. Search results and every table are unchanged; the
  shareable report draws its own plots and tables, and still leaves these sites out of them (next
  entry). Plots made before this release stay as they are, and that caption, shown above them too,
  says that a plot drawn before 2.8.1 leaves these sites out: run the search again for new ones (a
  Risk Card made earlier shows its saved plots). Covered by `PostProcess/test_top_plots.py` and
  `PostProcess/test_web_results_links.py`.
- **The shareable report did not say that its top-1000 plots and tables leave out the sites with
  0 or 1 mismatches + bulges.** Its Section 2 plots and its Section 6 tables, with their
  downloads `top1000.tsv` and `top1000_crispr_bulge.tsv` (and the Section 5 tables of the
  personal-assembly report, with `<name>_combined_top1000.tsv`), leave out the perfect matches
  and the off-targets with 1 mismatch or bulge, as before, with nothing on the page to say so. In
  the walkthrough's per-sample search that is 9 of its 18 sites: the four perfect matches and
  the five 1-edit off-targets, CFD 0.077 to 0.636. Each of these views now has a caption that
  says how many sites it leaves out and where they are: all in the recommended validation panel
  (`panel_top100.tsv`), the perfect matches first, and the 1-edit off-targets also in
  `mmb_le_1.tsv`. The tables and files themselves are unchanged. **Affected:** every report of a
  search that found a perfect match or a 1-edit site, from the web, `complete-search`,
  `generate-report` and `assembly-search`. **What to do:** take these sites from the validation
  panel or `mmb_le_1.tsv`, not from the top-1000 files; for a report made before,
  `crisprme.py generate-report --result-dir Results/<job>` writes one with the captions. Covered
  by `PostProcess/test_top_plots.py`.
- **The search form's bulge note and defaults did not match the installed indexes, and the docs
  said the web interface never builds an index.** With the reference index installed and 1 bulge
  selected, the note under Advanced options said that the first bulge search would build the
  reference index; for a variant panel whose genome and VCF files are installed but that has no
  index yet, it said there was "no raw genome to build one", although Settings can build it. That
  panel set the DNA and RNA bulges to 0, and with them Max edits to 4, and choosing Reference only
  again, or a panel with a 1-bulge index, did not give back 1, 1 and 6: a search submitted then ran
  with at most 4 mismatches + bulges, unless the user noticed (in the walkthrough data, a search on
  the panel `walk`, chosen after `walk2`, which has no index, found 15 of the 18 sites it finds
  with `walk` chosen straight away). The note now compares the bulges selected with the installed
  reference index and says when the search will build a deeper one first (a web search does, from
  the installed genome, once). For a panel with no variant index it says that only a 0-bulge search
  is offered and that the first one prepares the variant genome and a 0-bulge index (hours on a
  full genome), and to build the index in Settings ("Build an index locally") when the genome and
  VCF files are installed, or to download one otherwise. A search prepares the variant genome
  from VCF files one per chromosome, and only a build of the index splits a single
  multi-chromosome file, as the Settings card says: for a panel added as one such file (an upload
  or a server folder) the note now says to build its index in Settings first, or to add the panel
  again as one VCF file per chromosome, and Submit refuses its search with the same message. That
  search was accepted and failed within seconds (`ERROR: cannot open .../Genomes/hg38/.fa`,
  `Genome enrichment failed`), the status page saying only that the result encountered some
  errors and to submit it again, which failed the same way (2.8.0 too). The DNA and RNA bulges
  and the Max edits that the cap lowered come back as far as the cap allows them again, unless they were changed by
  hand in between: 1, 1 and 6 by default, on Reference only and on a panel with a 1-bulge index
  alike, also after several panels in a row. The web user guide, the Docker quickstart, the website
  and the data setup guide now say what a web search builds (a missing reference index; for a panel
  without a variant index, a 0-bulge one, from its VCF files one per chromosome), as does the
  message of the submit check. Covered by
  `PostProcess/test_web_bulge_notes.py` and `test/web/test_settings_vcf_datasets.py`.
- **A results link to a job without results gave a server error and a blank page.**
  `/result?job=<id>` for a job that does not exist, failed, was refused (an unfinished index),
  found no off-target or has not finished failed on the missing results file (HTTP 500 and only the
  navigation bar), and so did its Show Targets, sample and region pages. So did a job that failed
  at its last steps (results integration, plots or database) or was still in them: it already has
  its integrated results file, but not the other files these pages read. A link saved or emailed
  earlier could land there. These pages now say which it is, in the words of the job's status page,
  with a link to that page (a finished job whose results files were removed from its folder says
  so); the pages of a finished job are unchanged. Covered by
  `PostProcess/test_web_results_links.py` and `test/web/test_web_e2e.py`.
- **Results-page downloads that never became ready.** The Summary by Sample tab looked for
  `<job>.summary_by_samples.<guide>.txt`, but a search writes one file per criterion
  (`..._CFD.txt`, `..._CRISPR-Bulge.txt`, `..._fewest.txt`), so after 30 s it said "Download link
  unavailable"; it now links the file of the criterion selected, the one its table shows. The
  Show Targets page of Summary by Mismatches/Bulges looked for
  `Results/<job>/<job>/.<type>.<mm>.<size>.<guide>.targets.zip`, a path nothing writes, and said
  "Generating download link, Please wait..." for as long as it was open; it now links
  `Results/<job>/<job>.<type>.<mm>.<size>.<guide>.targets.zip`. Both Show Targets pages (a
  guide's and a sample's) stop asking after 30 polls (2.5 minutes) and then say that the link is
  unavailable, as Summary by Sample does. A job name containing `tsv` made the Show Targets zip
  go to a folder that does not exist (`tsv` was replaced by `zip` in the whole path); only the
  extension is replaced now. As before, a Show Targets download holds the rows of the table page
  shown. Covered by `PostProcess/test_web_results_links.py`.
- **The job status page held its View Results button twice** (two elements with the id
  `view-results`, as on the personal-assembly status page); once now, where it was shown.
  Covered by `PostProcess/test_web_results_links.py`.

- **A VCF dataset added in the web Settings page can be searched from the browser, per sample too.**
  A web variant search reads the dataset's sample list, `samplesIDs/<dataset>.samplesID.txt`, only
  after the search and post-analysis. Nothing in Settings wrote one for a dataset added there, and
  the Settings build passed no `--samplesID`, so a dataset added and built only in Settings ran its
  whole search and then failed (`ERROR: samples IDs processing failed on dataset ...`), was
  labelled `[sites-only (allele frequencies)]` on the search form, and could not run per-sample.
  Adding a dataset in Settings (an upload, or a registered server folder), or building its variant
  index there, now writes that list from the VCF headers when there is none, in the 4-column layout
  of the shipped lists: exactly the samples the VCFs genotype (a command-line search refuses a list
  that names a sample no VCF genotypes, #46, or that leaves out one they genotype), each with the
  population, superpopulation and sex an installed sample list gives it (a downloaded panel's, or
  yours; of the lists that give it a superpopulation, the last by file name), and with the dataset
  as its population and `unknown` superpopulation and sex when no list gives it a superpopulation
  (the shareable report reads every list for a sample's superpopulation, and a list that gave
  `unknown` to a panel's samples turned them unknown in the reports of the panel's searches).
  The list is written again when a file added to the dataset, or a build of its index, gives another
  one (a file with other samples, a sample list installed or removed since), and it goes when the
  dataset is removed in Settings. A list from anywhere else (one you wrote or edited, or a
  download's) is never changed: the page tells its own by the SHA-256 it keeps of it in the hidden
  `samplesIDs/.<dataset>.samplesID.sha256`. The Settings build passes the list, as a hidden one-line
  listing, `samplesIDs/.<dataset>.samplesID.list`, so it also builds the dict-less tiers (which
  searches of its index then read: see Changed): the dataset reads `[genotyped, phased]`
  (`[genotyped, unphased]` for an unphased VCF) and per-sample analysis is available. It passes a
  list only when it names samples the VCFs genotype: a sites-only dataset (no sample columns, as
  the `hg38_mega` VCFs) is built without one, as before, so the per-dataset allele-frequency
  registry put in place for it is left as it is. Removing the dataset in Settings removes the two
  hidden files too. Checked in the browser on a phased 6-sample dataset uploaded and built only in
  Settings, once per chromosome and once as a single multi-chromosome file named without the
  genome: the per-sample search runs to its end and names the same carriers, with the same allele
  frequencies, as the same panel built from the command line with `--samplesID`. Submit now refuses
  a variant search whose sample list is missing, with a message that says how to get one, rather
  than letting it fail at its end (for a sites-only dataset, which has no samples to list, it says
  so, and that a search reports such a VCF's variants only through a per-dataset allele-frequency
  registry, as the shipped `hg38_mega` index has; the note under the bulge options says the same of
  such a dataset, an upload or the `hg38_mega` VCFs a Settings download installs, with or without
  its index built in Settings, where 2.8.0's offered it a 0-bulge search and a build in Settings, or
  the bulges of the index built; the web user guide says so, and that the published
  `NRG_3_hg38+hg38_mega` index is the way to search the mega variants); and a genotyped dataset with no tiers yet reads
  `[genotyped, samples not indexed]`, not sites-only.
  **If you added a dataset in Settings,** build its variant index again there; to give its
  samples' populations and sex (the tiers count a sample of unknown sex as diploid on chrX and
  chrY), put your own list at `samplesIDs/<dataset>.samplesID.txt` first. A list put there, or
  written there again, once the variant index is built reaches its tiers only after you remove
  `Dictionaries/registry_<dataset>` and `Dictionaries/genotypes_<dataset>` from your data folder
  and build the index again: until then a build leaves the tiers as they are, from the list they
  were built with. A search takes its samples' populations and superpopulations from the list that
  is there, and a SNP's allele frequency from the tiers, so on chrX and chrY that frequency counts
  each sample by the sex the tiers were built with.
- **The Settings VCF upload records the reference genome you pick, and the search form offers the
  dataset for it.** The chunked uploader looked the genome up with selectors Dash 2's dropdown does
  not have and sent none, so `VCFs/.<dataset>.refgenome` was never written; and the search form
  offered only datasets whose name holds the genome's, so one named like the card's own example
  (`my_pig_vcf`) never appeared, even once its variant index was built. The uploader now sends the
  dropdown's value; an upload into a dataset with no recorded genome is refused until one is picked
  (the card already said it is required); and the search form offers a dataset for the genome its
  marker names, with the bulges its index supports. A dataset with no marker is offered by its name,
  as before, and now also for the genome of an enriched genome built from it
  (`Genomes/<genome>+<dataset>`).
- **A genome uploaded in Settings is laid out as every search needs it.** A FASTA of several
  sequences was stored as it was, so every search on it was refused with a command-line-only fix,
  and a UCSC `chromFa.tar.gz` kept its `chroms/` folder and an archive of `.fasta` files their
  names, so their index held no `.bin`; all were listed as installed. An upload is now laid out as
  every search needs it: every FASTA of an archive goes to the top of the genome folder as a `.fa`
  file (`chr1.fasta` as `chr1.fa`: an index is built from the `.fa` files only), a FASTA of several
  sequences is split into one file per sequence, and a FASTA of one sequence is named after it: a
  one-chromosome subset (`hg38_chr22.fa` holding `>chr22`) or a bacterial genome went in as
  `<genome>.fa`, and as a search takes each file for the sequence it is named after, every search of
  it found its off-targets and then dropped them all (`none survived post-analysis`), though its
  index build said done. (A genome downloaded by Direct URL or from UCSC as one FASTA of one
  sequence is named after it the same way, and `PostProcess/genome_layout.py --split` renames such a
  file too.) Each header is written as `>id` (see the entry on those). Hidden files of an archive
  are left out: the `._chr1.fa` that macOS `tar` adds beside `chr1.fa` (its file attributes) was
  installed too, and every search read it as a chromosome and failed, though the build said done. An
  archive with two FASTA files that would go in under one name (`chr1.fa` and `chr1.fasta`, or two
  files of one sequence) is refused. (An upload under the name of an installed genome now replaces
  it: see Changed.)
  **A genome uploaded before** this fix that holds a multi-sequence FASTA, a `chroms/` folder,
  `.fasta` files, `._` files or a FASTA not named after its one sequence: remove it in Settings with
  the indexes built on it (*Remove installed data*), and any `Genomes/<genome>+<dataset>` variant
  genome from your data folder, then upload it again. (An index built from a multi-sequence FASTA
  holds the sites of every sequence under the name of the first: kept, it gave a chr2 off-target as
  `chr1:37386` instead of `chr2:17381`.)
- **`build-index-only` fails on a genome folder it cannot index, and never puts in place an index
  with no `.bin`.** `index-genome` indexes the `.fa` files at the top of the genome folder only and
  exits 0 with an empty index when there are none (a `chroms/` folder, `.fasta` names, gzipped
  FASTAs); `build-index-only` put that index in place, and the Settings page showed the build as
  done, though every search refuses an index with no `.bin`. It now ends with an ERROR (exit status
  1) that says what to do: before it builds anything, for a folder with no `.fa` file at its top,
  with a FASTA of several sequences (which every search refuses too; the message says to remove the
  indexes built from the folder while it held that file), with a FASTA of one sequence not named
  after it (`walkone.fa` holding `>chr1`, whose off-targets every search found and then dropped; the
  message gives the `mv`, or `genome_layout.py --split`, which renames them all) or with a header of
  more than `>id` (see the entry on those); and, putting nothing in place, when the engine writes no
  `.bin` for the reference or the variant genome. A reference index with no `.bin` that an earlier
  run left is no longer taken for present (the run said `Reference index already present` and the
  Settings page showed the build done, though no search uses it): the run says to remove it. A
  genome of one FASTA per sequence, each named after its sequence and with a header of `>id` (see
  the entry on those), builds exactly as before.
- **A single multi-chromosome `.vcf.gz` without its `.tbi` builds a variant index.** The
  documented auto-split read the file by region through its index, so a file uploaded alone (the
  Settings uploader takes one file at a time) failed with `Could not load .tbi index ...
  Auto-splitting the VCF dataset into per-chromosome files failed`. A file with no `.tbi` or `.csi`
  is now indexed first, in a scratch folder (a registered server folder is never written to); a
  plain-gzip file, which tabix cannot index, is first recompressed there in bgzip format. What
  tabix and bcftools print goes to stdout (a warning of theirs on stderr fails a pipeline stage),
  and an unsorted file fails with their reason and the `bcftools sort` to run. The split folder now
  gets the same permissions as any other folder made there, not the `0700` of the temporary folder
  it came from. Per-chromosome datasets are not touched, as before.
- **No false "Samples degraded ... Re-download this index" alert after a Settings variant build.**
  The alert (new in this release) is meant for an index download whose genotype store did not
  install, but it matched any `genotype store` text, so the line every variant build prints
  (`[indel-snp] phased indel genotype store: ...`), and a publish's, raised it: wrong advice, as a
  local build has nothing to re-download. It now matches the download's own notes only, and is
  checked for `Download index` jobs only.
- **The Settings page says when a stopped build left its build directory behind.** A `docker stop`
  during a Settings build kills it before it can clean up, and each later container, with a new host
  name, cannot tell whether that build still runs, so it leaves the hidden directory (which can be
  as large as the finished index or enrichment), with a line on stdout that the page showed at most
  in the full log of a failed build. When a Settings job ends, done or failed, the page now names
  each such directory still there, with its size, and says to delete it once no other CRISPRme
  container is building. The Docker quickstart and `docs/TROUBLESHOOTING.md` give the command.
- **An annotation BED whose file name names no genome can be enabled; a second upload of the same
  bytes is added.** The upload said "Enable it under 'Manage annotations'", but that card offered
  only BEDs whose file name holds the genome's, so `walk_regions.bed` was offered for no genome. A
  BED whose file name names no installed genome is now offered for every genome, to enable for the
  one its coordinates are on; one that names an installed genome is still offered for that genome
  only, and the card says so. The upload widget is emptied after each file, so a next file with the
  same bytes (a copy under another name) is added, where nothing happened.
- **Settings: the "Started — progress is shown in the Activity panel" note is no longer shown as an
  error, and goes when its job ends;** the VCF card no longer lists "a URL" as a source it does not
  offer, and says that a single multi-chromosome file's `.tbi` is optional and where the dataset's
  sample list is; the web interface guide no longer says that custom VCFs and PAMs need the command
  line and a server restart, nor that an annotation upload takes a `.bed.gz`.
- **The shareable report's "By superpopulation" chart keeps a sample's superpopulation when a
  sample list read after it gives none.** The report reads every list of `samplesIDs/` and took a
  sample's superpopulation from the last list (by file name) that names it, so a list that gives
  it as `unknown` or `NA` (one you wrote for your own dataset of some of a panel's samples, or one
  the Settings page wrote before a panel naming them was installed) turned those samples unknown in
  the reports of the panel's searches. A list that gives no superpopulation no longer replaces one
  another list gives; where lists give two, the last one's is kept, as before.
- **`Other_motifs` and the alternative alignments count and list each reference alignment once.**
  The merge step of a search, which keeps each site's best alignment and lists the others as
  alternative alignments, took a site's reference rows as they came, and two steps before it give it
  the same alignment more than once: each variant dataset's post-analysis carries every row of the
  one reference search, and on the dict-less tiers (searches of a `--samplesID` build, of a
  downloaded index such as the default one, and of a variant index built in the web Settings page)
  the post-analysis also gives the reference alignment of a variant window on the plus strand again.
  So a search that read the tiers counted each reference alignment over a SNP twice in
  `Other_motifs` (`444` where the dictionaries gave `222`), a search of two variant datasets counted
  every reference alignment once per dataset (`491` where one dataset gave `245`), and a per-sample
  search's file of alternative alignments listed each of them as many times, a copy of the site's
  best alignment among them. On chr22 of the default index, a per-sample search gave 6152 rows for
  its 4941 alternative alignments, and 280 of its 1940 sites a higher `Other_motifs` (280 of 2356 at
  population level); on a 6-sample panel searched with a second dataset, 3779 rows for 1887. Each
  reference alignment is now kept once. Rows equal in every column but `#Seq_in_cluster` and the two
  score columns are one alignment: each dataset scores the rows itself, and CRISPR-Bulge can give
  one alignment two values (`4.3390600000000004e-23` and `4.33904e-23`), of which the higher stays.
  What changes is `Other_motifs` in the integrated table and on the results page, the
  `#Seq_in_cluster` columns of the `bestMerge` table, the file of alternative alignments and the
  `observed_haplotypes_raw` file made from it. The best alignment of each site, its scores, carriers
  and allele frequencies are as before, `observed_haplotypes.tsv` and the report do not change, and
  a search of one dataset on its dictionaries, or of the reference alone, is unchanged (a search
  with a sites-only dataset changes further: see the entry on those). Run a search again for these
  counts and lists.
- **A search with a sites-only dataset lists each site once and loses none; a VCF with no `AF` keeps
  a variant's best alignment.** The merge step of a search sorts each criterion's rows by guide,
  chromosome, position and score before it makes one row of each site, and its sort counted columns
  by blanks, so an empty column moved the later ones up. A row of a sites-only dataset (`hg38_mega`,
  alone or beside another dataset, since 2.5.2) has an empty `Samples`, so it went by its rsID and
  not its guide: such rows came before or after all the others, and the merge, which starts a new
  site only when the position rises, took unrelated sites for one. A site was listed more than once;
  a variant row was marked `Not_found_in_REF` (a `VARIANT` off-target in the report) though its site
  has a reference row; a site could lose its row altogether; and in a per-sample search a row of
  alternative alignments could pair the three criteria's alignments across sites, so
  `observed_haplotypes.tsv` gave a site another site's variants. The sorts now read the
  tab-separated columns, and a variant both datasets give is one row, with the genotyped dataset's
  carriers and both allele frequencies. On chr22 (guide `CTAACAGTTGCTTTTATCACNNN`, 4 mismatches, 1+1
  bulges), `hg38_mega` alone goes from 1621 rows to 1384, rows within 3 bp of another from 556 to 0,
  `Not_found_in_REF` rows from 659 to 422, and it lists 50 sites it did not (the best at
  chr22:50091459, CFD 0.022); the report's `REFERENCE` and `VARIANT` off-targets go from 766 and 659
  to 962 and 422, and its CFD >= 0.05 net from 53 sites to 46. The default index with `hg38_mega`
  goes at population level from 3015 rows to 2520 (within 3 bp 997 to 4, `Not_found_in_REF` 2053 to
  1558, 21 sites more); per sample, with the next entry's fix, from 2406 rows to 2137 (671 to 2,
  1444 to 1175, 73 sites more), and its rows of alternative alignments with the fewest or the
  CRISPR-Bulge block more than 100 bp from the CFD block go from 28 and 27 to 0, and its haplotypes
  with a variant more than 1 kb from their site from 26 to 0. A row with only its `AF` empty (a VCF
  with no `AF`, which the input check warns about: every variant on the dictionaries, every indel on
  the tiers; a record that has `AF` at another place in `INFO` than the VCF's first record, by the
  known limit on the place of `AF` under Changed: its indel on any index, as are 91,950 of the
  102,665 indels of HPRC's chrY, and its SNP on the dictionaries) stayed at its site but went by its
  REF score, so the merge could keep a lower-scoring alignment of a variant: on a 6-sample panel
  with no `AF`, the perfect match a deletion makes at chr2:10000 read CFD 0.9 with a bulge and now
  reads 1.0 with none, and the report's perfect matches go from 3 to 4. A search whose rows have no
  empty column (the default index alone, a VCF with `AF` at one place in `INFO` in every record, the
  reference alone) sorts as before. **If you searched a sites-only dataset, a VCF with no `AF` or
  one with `AF` at more than one place in `INFO` (such as HPRC's chrY, or a VCF merged with
  `merge_vcf_panels.sh`),** run the search again.
- **A sites-only dataset goes the population-level way in a per-sample search too, as the command
  line said it did, and loses no multi-variant worst case there.** A sites-only dataset
  (`hg38_mega`) has no genotypes for a per-sample search to resolve, and `complete-search` said that
  `the population-level analysis runs instead`. It did not: the dataset's rows went through the
  per-sample path, which joins two variants only through carriers they share, and it has none, so a
  site that takes two variants together lost its row, and others scored lower, with no warning.
  Installing the default index and `hg38_mega` lists both for a search
  (`docs/PRECOMPUTED_INDEXES.md`), and the two then ran that way with no mode flag. Now each dataset
  goes by its registry (its `data_type`, or for a registry that has none its aggregation): a
  sites-only dataset's post-analysis is the population-level one whatever the search's mode.
  `--per-sample` on sites-only datasets alone is the population-level analysis (the same files as
  with no flag), with a WARNING on stdout. Beside a genotyped dataset, whose rows stay per-sample,
  `complete-search` says which goes which way. With no mode flag a phased dataset beside a
  sites-only one now runs per-sample whichever name sorts first; with the sites-only name first it
  ran population-level. On chr22 (guide `CTAACAGTTGCTTTTATCACNNN`, 4 mismatches, 1+1 bulges),
  `hg38_mega --per-sample` goes from 1318 rows to 1384, the table of `hg38_mega` with no flag,
  byte for byte, and lists 63 sites it did not (with the TRAC guide `CTCTCAGCTGGTACACGGCA` beside
  it, at 4 mismatches + 1 DNA + 1 RNA bulge, from 3,605 rows to the 3,801 of the run with no
  flag, 3,802 with this release's indel-row fix as well; the other counts in this entry are
  from before that fix); the default index with `hg38_mega`, per-sample as it runs with no
  flag, goes from 2077 rows to 2137 (`Not_found_in_REF` 1115 to 1175, alternative alignments
  5863 to 6226, `observed_haplotypes.tsv` 1556 rows to 1796). It lists 57 sites it did not and loses none, 14
  sites score higher and none lower (chr22:34270481 from CFD 0.173 to 0.233, and chr22:22881199
  reads 0.274 where chr22:22881195 read 0.262), and the report's CFD >= 0.05 and >= 0.2 tables
  each gain one site. On a denser search of the two (chr19 and chr21, 5 mismatches, 2 DNA and 2
  RNA bulges, guides CTAACAGTTGCTTTTATCAC and CTCTCAGCTGGTACACGGCA), 249 sites of `hg38_mega`
  searched alone were not in its table (the best chr19:2433201, CFD 0.533) and 411 scored lower
  there (chr19:388343, 0.503, read 0.114). Now each site that either dataset gives alone is in the
  table with its CFD or a higher one, but for 29 with a CFD of at most 0.002 that the merge step
  joins, as before, to a site within 3 bp on the other strand that scores at least as high. The
  table goes from 49,193 rows to 49,452, and its sites with a CFD >= 0.05, >= 0.2 and >= 0.5 from
  1,273, 138 and 5 to 1,316, 151 and 7. A sites-only dataset's rows have no carriers and read
  `putative` in the report's Observed column (`observed` for one variant). A search with no
  sites-only dataset, `hg38_mega` with no flag and any search at `--population-level` are
  unchanged, byte for byte. **If you ran a per-sample search with a sites-only dataset,** run it
  again. Covered by `PostProcess/test_sites_only_per_sample.py`.
- **A command-line search of two datasets is no longer refused because only one has its VCFs on
  disk.** The input check of `complete-search` compared the samples of all the `--samplesID` lists
  with the VCFs on disk (#46). With `hg38_walk`'s VCFs there and `hg38_walkB` installed as an index,
  it stopped with `--samplesID lists 3 sample(s) genotyped in no VCF (B4, B5, B6)`, and told you to
  filter a list that was right; so too beside a sites-only dataset, on disk or not, whose VCFs have
  no sample columns and whose list names `1000G2021` and `HGDP`. Each step that leads there is
  documented (`download --what vcf` for one dataset, several indexes in one list, your own cohort
  beside a dataset). Each list is now compared on its own: up to as many lists as the search names
  such datasets, those that name no sample of the VCFs on disk, are left out. A list that names some
  of them and others they lack still stops the search, with those others named; so does a list of no
  dataset when every dataset's VCFs are there. Measured on a 6-sample panel, the search that was
  refused gives the same table as with both datasets' VCFs on disk, and as with neither. A web
  search does not run this check and is not affected. Covered by
  `PostProcess/test_samplesid_overlisting.py`.
- **A variant build that runs out of memory as it writes its tiers ends with a message, and no
  longer hangs.** `build-index-only --samplesID`, and in this release every variant build in the web
  Settings page, writes the dict-less tiers and the phased indel genotype store in forked workers,
  one chromosome each. The pool they ran in did not see a worker die: when the OOM killer took one,
  the run waited for good, at 0% CPU, with nothing on stdout or stderr. In Settings the build read
  `running` for ever, with its buttons locked and every later job queued behind it, until the
  container was restarted; the same build finished in 2.8.0, which wrote no tiers. A worker that
  dies now sends the chromosomes left to one worker at a time, with a WARNING on stdout, and the
  build goes on if they fit. If a worker dies then too, the run ends with exit status 1 and an ERROR
  that says memory is the likely cause, names `CRISPRME_TIER_WORKERS` (`CRISPRME_INDELGT_WORKERS`
  for the store), and says how to go without what it could not write; Settings shows the build as
  failed with that message. A run with one worker, or of a dataset of one chromosome, which did not
  hang but died at exit status 137 with no message, now ends with that ERROR too. What it could not
  write stays marked unfinished, so a search refuses it, and the next run writes the rest; no
  variant index is built by that run. To build with no tiers, remove them as the message says and
  run `build-index-only` from the command line with no `--samplesID`: the Settings page has no way
  to. No worker outlives a run that is killed outright either, one that waits for its next job looks
  for the run every few seconds. Measured on a synthetic panel of 3000 samples and a SNP every 3 bp
  on 3 x 50 kb: with a limit of 1.5 GB the Settings build reads `failed` with the message after 5 s,
  and with 6 GB, where three workers at once are too many, the build finishes one chromosome at a
  time. A build with memory enough writes the same files as before, byte for byte, and so does that
  one.
- **A genome whose FASTA headers carry a description, or whose lines end in CRLF, no longer indexes
  as done and then loses every search's results.** CRISPRitz names a chromosome after the whole
  header line, and the pipeline splits on blanks, so the FASTAs NCBI, GENCODE, Ensembl and GATK ship
  went wrong, each in its own way, with the same sequence that gives 7 sites under a plain `>chr1`.
  An NCBI `>NC_000913.3 Escherichia coli str. K-12 substr. MG1655, complete genome` or a GATK
  header: exit status 0, `No off-targets found` (in the browser, `Finished: no off-targets were
  found`). GENCODE `>chr1 1`: 7 sites, but with `chr1 1` for a chromosome and `NA` for every
  annotation. Ensembl `>1 dna:chromosome ...`: the search fails at integration (`Start coordinate is
  too large ... BEDOPS`). CRLF: 451 KB of warnings on stderr at exit status 0, and `No off-targets
  found`. A variant build on `>chr1 1` failed with `Indels indexing failed`. An upload in Settings,
  a Direct URL or UCSC download and `genome_layout.py --split` now write each header as `>id`, and
  every line with no CR, also for a FASTA already named after its sequence; a file that needs none
  of this is not touched. Each of those genomes then gives the sites and table of the same sequence
  under a plain header, through the browser and the command line, and a variant build on one gives
  the same table too. A folder left with such a file is refused before anything is built or
  searched: `build-index-only`, `complete-search` and a web search end with an ERROR that gives the
  `--split` command and says to remove the indexes built from the folder as it was (`--split` lists
  them). A search looks for CR line ends in the first two lines of each file, and
  `build-index-only`, which reads the whole genome anyway, in the whole file: one whose first 100
  lines end in LF and the rest in CRLF built at exit status 0, with 402 KB of warnings on stderr,
  and every search of that index found nothing (a search that built its own failed, on those
  warnings); its build is refused now. So is a CR that only ends a file, on its last line or after
  its last LF: the index build takes a CR on a line that ends in LF for a base, and the variant
  enricher keeps every CR, so with a PAM in the last bases of a sequence the build wrote engine
  warnings on stderr at exit status 0 (`The character () of the PAM is not part of the IUPAC
  nucleotide nomenclature`), and a search of that index failed (`searchTST (index search) failed
  (signal SIGSEGV)`) or reported other rows than the file with no CR (a variant search, from a lone
  CR after the last LF that the reference build does not read: 19 rows for 18); an upload, a
  download and `--split` write such a file with no CR. Such an index is refused as well, where its
  `.bin` names show it: it holds the old names once the FASTA is written as it should be, and
  every search of it went on losing results, and a build took it as present. An index built from a
  FASTA with a clean header line and CRLF after it has `.bin` names that do not show it, so it is
  not caught: remove it as the ERROR says. A sequence id that holds `|`, `;`, `'`, `"`, `$`, `(`,
  `)`, `&`, `<`, `>`, a
  backquote or `#` (`gi|49175990|ref|NC_000913.2|`, a PanSN `HG01255#1#CM086702.1`) is refused too:
  a search of one failed in a shell command (`/bin/sh: Syntax error`), or, for `#`, with `none
  survived post-analysis`. So is an id that starts with `-` or `.`: a search of `-x` or `.x` beside
  `b` ended with exit status 0 and the off-targets of `b` alone, none of the 7 of the other, its
  on-target among them (`grep` took `-x` for an option, and the search left out the hidden file
  `.x.fa`). Such an id is refused by a build and a search, and by an upload, a download or `--split`
  when they write its file (a FASTA of several sequences, one not named after its sequence, or one
  whose header is more than `>id` or whose lines end in CR); a file already named after such an id,
  with a plain header, goes in as it is (an upload of an archive leaves out a hidden file such as
  `.x.fa`), and its build is refused. Measured character by character through the real command line,
  `.`, `:`, `_`, `-`, `=`, `,`, `+`, `@`, `%`, `^`, `~` and `!` work inside an id, and all of them
  but `-` and `.` at its start, where `~` works only if no user of the machine has the name that
  follows it (`~root`, and `~` alone, made a search fail in its post-analysis). So do `*`, `?` and
  brackets in an id that matches, read as a shell pattern, no other name of its folder (see the next
  entry) and no file of CRISPRme's `PostProcess` folder, where the post-analysis runs: `HLA-A*01:01`
  and `KIR2DL1*001` worked, but `a*` matches `adjust_cols.py` there, and a search of it failed. A
  file whose lines end in CR alone is refused by `--split`, which says to convert it, as its first
  line holds the whole file. **If you have such a genome,** run `python PostProcess/genome_layout.py
  --split <genome folder>`, remove the indexes it names, and build again, or remove it in Settings
  and upload it again. A search of a genome of plain headers is unchanged. Covered by
  `PostProcess/test_genome_layout.py` and `PostProcess/test_build_index_only_layout.py`.
- **A genome folder in which a sequence id, read as a shell pattern, matches the name of another
  sequence is refused; a search of it failed, or lost that sequence's off-targets.** The search
  script and its post-analysis take each sequence's name into shell commands as it is, where an id
  that holds `*`, `?` or `[` is a pattern that stands for every file name it matches. In a folder
  where it matches the name of another sequence (`HLA-A*02:10` matches `HLA-A*24:02:10`, `c[12]`
  matches `c1`, `seq?1` matches `seq01`), a search failed, at its start (`basename: extra operand`)
  or in its post-analysis, whose steps for the two sequences removed, read or wrote each other's
  files; or, depending on the names and on the order those steps ran in, it ended with exit status
  0 and none of that sequence's off-targets: with `--thread 1`, all 7 rows of `HLA-X*03:01:01`
  beside `HLA-X*01:03:01:01`, its on-target among them, and so for `c[12]` beside `c1` and `seq?1`
  beside `seq01`. The HLA sequences of the GATK GRCh38 FASTA (`Homo_sapiens_assembly38.fasta`),
  whose headers this release writes as `>id` (see the entry above), are such a folder: 10 of their
  525 ids match others, and, downloaded by Direct URL, they indexed as done and every search of
  them failed at its start. `build-index-only`, `complete-search` and a web search now refuse such
  a folder before anything is built or searched (a build in the web Settings page reads `failed`),
  with an ERROR that names the files whose ids match another's (10 at most) and says to rename
  those sequences, header and file, with none of those characters, or to remove them. With those 10
  renamed (`HLA-A_02:10`), the HLA sequences build and search, and the guide `CCAGGCAGTGACAGTGCCCA`
  finds its perfect match in each of the 135 HLA-A sequences. An id that holds one of those
  characters and matches no other name is taken as before (`HLA-X*03:01:01` beside
  `HLA-Y_01:03:01:01` gives the same table), and a search of a genome with no such id is
  unchanged. **If you have such a genome,** rename or remove the sequences the ERROR names, remove
  the indexes built from the folder, and build again. Covered by `PostProcess/test_genome_layout.py`
  and `PostProcess/test_build_index_only_layout.py`.
- **A genome downloaded by Direct URL from an archive with two FASTA files of one name is refused;
  one of them no longer replaces the other.** Each FASTA file of the archive went to the top of the
  genome folder under its file name alone, so of `a/chr1.fa` and `b/chr1.fa` (the two haplotypes of
  an assembly, say) one replaced the other, with exit status 0 and no message (the web Settings page
  read `done`), and every search was of the one left. The download now stops with a message that
  names the two files, and nothing is installed (the page reads `failed`): a genome installed under
  that name is kept as it was. An upload in Settings refused such an archive already. An archive
  with no two FASTA files of one name goes in as before, file for file. **If you downloaded such an
  archive,** remove the genome it gave in Settings, with the indexes built on it, and install the
  genomes it holds each under a name of its own. Covered by `PostProcess/test_genome_layout.py`.
- **A genome download that is refused leaves the genome installed under its name as it was.** A
  Direct URL or UCSC download removed the genome installed under its name before it laid out its
  own files there (split a FASTA of several sequences, named a FASTA of one after it, wrote each
  header as `>id`), so when that step refused it, no genome was left under the name: `crisprme.py
  download --what genome --source url` of a `.fa.gz` holding `>-x`, or two sequences `>a`, over an
  installed genome ended with exit status 1, its message, and no genome under that name (in 2.8.0,
  the one of two sequences `>a` did the same). The download now lays out its files in its staging
  folder, as an upload in Settings does, and puts them in place of the installed genome only once
  that is done: one that is refused leaves it as it was (the web Settings page reads `failed`, with
  the message). A download with a FASTA whose sequence would go in under the name of another file
  of it (`all.fa` holding `>chr1`, beside `chr1.fa`), which ended in a Python traceback, now ends
  with a message: `all.fa: cannot split -- chr1.fa already exists`. A download that is not refused
  goes in as before, file for file. **If a refused download removed a genome,** install it again.
  Covered by `PostProcess/test_genome_layout.py`.

- **On a search that reads the dict-less tiers, the REF alignment of a SNP off-target marks its
  mismatches again, and its REF seed and non-seed counts include them.** A search reads them on
  every chromosome for which its variant index carries the per-sample genotype tier
  (`Dictionaries/genotypes_<dataset>/`): the indexes on Hugging Face that ship it (the default
  `NRG_3_hg38+hg38_HGDP1kGP` among them), every index built with `build-index-only --samplesID`,
  and, in this release, every index built or built again in the web Settings page. A sites-only
  index such as `hg38_mega`, an install downloaded with `--no-genotypes` and an index built
  without `--samplesID` have no genotype tier and are not affected. On an affected search, an
  off-target that SNPs create or change (a row of `alt` origin whose variants are SNPs) had its
  `Aligned_protospacer+PAM_REF` written all in upper case, so `Seed_mismatches+bulges_REF` and
  `Non_seed_mismatches+bulges_REF` left out the reference's mismatches and counted only the row's
  bulges (in `fewest_mm+b` only its RNA bulges, see the next entry), in all three criteria
  (`highest_CFD`, `fewest_mm+b`, `highest_CRISPR_BULGE`). A search of an index's dictionaries marks
  them in lower case, as CRISPRme always has. The fewest mismatches and bulges plot
  (`imgs/CRISPRme_fewest_top_1000_log_for_main_text_<guide>`, `.png` and `.pdf`, and the same plot
  on a Personal Risk Card, in the web or from `generate-personal-card`) drew the reference point of
  such an off-target at its bulge count, 0 for one without a bulge, so a variant that removes
  mismatches looked like one that adds them. Per-sample searches have had this since 2.4.0,
  population-level ones since 2.5.2. The counts of this entry and the next are of their fixes
  alone, on the code before them: the fixes of the merge step and of indel rows in this release
  change these searches too, the second with another count of indel rows. On the default index, a
  per-sample search (guide ACTGAAATCTGTAAGCAGGC, 4 mismatches, 1 DNA and 1 RNA bulge) had 71,110
  such rows of 189,949 for `highest_CFD` (68,348 for `fewest_mm+b`, 65,294 for
  `highest_CRISPR_BULGE`); for example chr7:66994206 (-) read `ACTGAAATCTGTAAGCAGGTGGG` with REF
  seed / non-seed 0 / 0 for its one mismatch. The tier path now writes these columns as the
  dictionary path does: each protospacer base that differs from the guide in lower case
  (`ACTGAAATCTGTAAGCAGGtGGG`, 1 / 0), except at a DNA-bulge column; the PAM stays in upper case.

  The pipeline breaks ties between rows by their whole line, which includes this column, so two
  more things change on these searches. First, rows that its sort holds as tied (on the CFD, then
  on the fewest mismatches and bulges) can come out in another order among themselves. On the
  per-sample search above, 5,124 of the 189,949 rows are at another place in the results and
  otherwise the same (1,285 of 732,270 in the alternative alignments); 4,598 of 205,415 on a
  population-level search of the same index (guide CTAACAGTTGCTTTTATCAC); and with guide
  CTCTCAGCTGGTACACGGCA, 1,549 of 128,730 per-sample and 2,199 of 150,103 population-level. What
  reads the rows in file order follows. The report's tables can list tied rows in another order
  (`data/cfd_ge_0.05.tsv` on all four searches; `data/cfd_ge_0.20.tsv`, `data/mmb_le_4.tsv`,
  `data/top1000.tsv` and `data/top1000_crispr_bulge.tsv` on some; `data/panel_top100.tsv` and
  `data/crispr_bulge_gt_0.tsv` on a fifth, per-sample with guide GAGTCCGAGCAGAAGAAGAA; no row of them
  changed), and so can `observed_haplotypes.tsv` (61 lines at another place on that fifth search,
  where no site reports another row) and the perfect-match banner. Any top-1000 plot can draw tied
  points in another order:
  `imgs/CRISPRme_CFD_top_1000_by_variant_effect_<guide>` on all four,
  `imgs/CRISPRme_CFD_top_1000_log_for_main_text_<guide>` and
  `imgs/CRISPRme_CRISPR_BULGE_top_1000_*_<guide>` on some, and the report's figures from the same
  rows. Where tied rows straddle the cut of 1000 of a list or plot, a by-variant-effect plot for
  instance, which of them make the cut can change too; on these four searches every list and plot
  kept its sites.

  Second, where a row of SNPs and a row with an indel (alone or with a SNP) give the same alignment,
  with the same start, score, mismatches and bulges and the same number of carriers, at least one,
  the row of SNPs is now always the one reported and the other goes to the alternative alignments
  (which a per-sample search lists). Such a tie used to fall to that whole-line sort: on the tier
  path the upper-case REF of the row of SNPs put it first nearly every time, and with the marks back
  the sample IDs would have decided. At the ties that did go to the row with the indel, the row of
  SNPs now takes its place, with its own variant, rsID, allele frequency and carriers and, where the
  two differ, PAM creation and REF and risk scores. That is 4 sites for `highest_CFD`, 4 for
  `fewest_mm+b` and 3 for `highest_CRISPR_BULGE` on the per-sample search above, and one site for
  all three criteria on each of the other three (with guide CTCTCAGCTGGTACACGGCA, chr13:110666221,
  from a row without an rsID to rs534552989), none of them in a report table. It is also what a
  search of the dictionaries reports at these sites, but for `fewest_mm+b` and
  `highest_CRISPR_BULGE` at chr14:43078564. The counts made from the reported rows' carriers move by
  one accordingly (`*.summary_by_samples.*`, `.<job>.PopulationDistribution_*`, on these searches one
  population distribution plot, and the report's population figure), and at population level
  `observed_haplotypes.tsv` can give other lines for such a site. On the dictionary path such a tie
  is rare: none on chr21 and chr22 of the default index with these three guides, where no row moved.
  The rows of a sites-only index have no carriers and keep the order they had. A search of the
  reference alone gives the same results byte for byte but for the columns of the next entry, and so
  does a search of an index without the tiers, except where a row of SNPs and a row with an indel tie
  as described: in a search of two such datasets, one of which gives the SNPs and the other the
  indels (47 of 1,837 rows on a panel with such ties planted), and, with the fix of indel rows in
  this release, in any search of one.

  The set of alignments reported (best and alternative), the scores and every other column are
  otherwise unchanged. To correct results made before, run the search again (`generate-report` alone
  reads the table as it is). Covered by `PostProcess/test_tier_ref_columns.py` and
  `PostProcess/test_representative_tiebreak.py`.

- **On a search with DNA bulges, the `fewest_mm+b` seed and non-seed counts include them, as those of
  the other two criteria do.** `Seed_mismatches+bulges_REF_(fewest_mm+b)`,
  `Non_seed_mismatches+bulges_REF_(fewest_mm+b)` and their two `_ALT_` columns left out a row's DNA
  bulge, so seed + non-seed came short of `Mismatches+bulges_(fewest_mm+b)` by it, and the same
  alignment read differently in this block and in `highest_CFD` and `highest_CRISPR_BULGE`. This
  affects every search with `--bDNA` of 1 or more, of any index or of the reference alone, and the
  haplotype tables of `assembly-search`, since at least 2.2.0. For example chr6:122734951 (+), spacer
  `A-CTGAAATCTGTAAGCAGGCNNN`, read ALT seed / non-seed 1 / 3 in `highest_CFD` and 1 / 2 in
  `fewest_mm+b`, for 4 mismatches and bulges; both now read 1 / 3. Such rows were 170,355 of 189,949
  on the per-sample search of the entry above, 181,836 of 205,415 on the population-level one, and
  114,865 of 128,730 and 133,747 of 150,103 with guide CTCTCAGCTGGTACACGGCA. Only these four columns
  change, on those rows, in `*_integrated_results`, `*_all_results_with_alternative_alignments`,
  `*_observed_haplotypes_raw`, the results database and what reads it (the web tables that list them,
  such as Query Genomic Region with the fewest criterion selected, and a Personal Risk Card's
  targets file); no plot or report table reads them. To correct results made before, run the search
  again. Covered by `PostProcess/test_seed_counts_dna_bulge.py`.

- **A search that reads the dict-less tiers no longer lists a minus-strand reference alignment with
  the letters of the plus strand.** For a variant window on the minus strand the tier path also
  wrote the window's reference alignment, from the plus-strand letters. They usually fail its
  mismatch and PAM checks, and no row came of it, but on a near-palindromic guide they pass: a row
  went out with strand `-`, those letters and the scores they get, and one more in `Other_motifs`.
  The reference search holds the true alignment of such a window when it is within the search's
  mismatches and bulges, so no row is written for a window on the minus strand now. Measured with
  the fix of the merge step in this release and before that of indel rows, on the default index,
  guide CTCTCAGCTGGTACACGGCA, 4 mismatches, 1 DNA and 1 RNA bulge, genome-wide: per sample, 5 of
  309,218 rows of alternative alignments go (chr1:147073620, chr16:12583323, chr16:85966126,
  chr6:5506134, chrX:150119503, none of them a site's best); `Other_motifs` goes down by one on
  the 5 rows of those sites in the table and the database, of 128,730, and on 76 rows of
  alternative alignments, one of which, at chr16:12583323, reads strand `+` for its CRISPR-Bulge
  block, where it paired the wrong row (`*_observed_haplotypes_raw` follows); nothing else changes
  in the table, in `observed_haplotypes.tsv` or in the tables of the report. At population level
  `Other_motifs` goes down by one on the same 5 rows, of 150,103, and one row's CRISPR-Bulge score
  moves in its last digit (chr16:1434667, `3.58341e-18` to `3.58338e-18`, as the scorer's batches
  shift); nothing else changes. With more mismatches and bulges such a row can be a site's best,
  and a site can have several. On chr19 and chr21 with 5 mismatches, 2 DNA and 2 RNA bulges, this
  guide and CTAACAGTTGCTTTTATCAC, per sample, 6 of 46,829 sites reported one as their best:
  chr19:28563886, with a CFD of 0.007, now reports a variant alignment with 0.006, and
  chr19:44589953, chr19:50205996, chr21:14062304, chr21:36964620 and chr21:45983672, with a CFD of
  0, now report a variant alignment and `Not_found_in_REF` `y`, as no reference alignment is left
  at the site (chr21:45983672 on strand `+`). `Other_motifs` goes down at 20 sites, by 1 to 10; 58
  of 316,189 rows of alternative alignments go, and at the sites that lost one the others pair
  differently across the three criteria; and the CRISPR-Bulge scores of 24 rows move in their last
  digit. At population level, with `hg38_mega` beside the default index, 5 sites change a best
  alignment so (4 for `highest_CFD`), and a sixth reads `y` for `Not_found_in_REF`. A search of
  the dictionaries, or of the reference alone, had no such row and is unchanged. Covered by
  `PostProcess/test_tier_ref_columns.py`.

- **A variant search no longer fails when a chromosome's indels hold no site of the PAM** (a
  regression of this release's CRISPRitz pin, like the SNP-only chromosome above, with another
  trigger). `build-index-only --vcf` builds one indel sub-index per chromosome from the short
  windows around that chromosome's indels. When none of them holds a site of the PAM, `buildTST`
  writes no `.bin` there, and CRISPRitz 2.9.1 refuses to search an index directory without one, as
  it should for a broken one. The search therefore stopped with exit status 1, reported at
  "Post-analysis SNPs" with `ERROR: no .bin index files found in '.../TTTV_2_fakechr3/'`, where
  2.8.0 returned the correct report. **Affected:** variant indexes built for a PAM whose sites are
  rare enough, on a dataset with few indels on some chromosome: the shipped Cas12a (TTTV, TTTN) and
  SpCas9-VRER (NGCG) PAMs on a test genome whose chr3 carries a single deletion; NRG, NGG and
  SaCas9 (NNGRRT) had a site there. The same failure followed a search that rebuilt a missing
  INDELS index itself. `pool_index_indels.py` now writes `.no_targets` into such a sub-index, after
  checking by `buildTST`'s own rule (the check build-index-only already makes) that no window holds
  a target, and the search skips that chromosome as it skips one without indels. The record travels
  with the index, so a copied or downloaded index needs nothing else. An index built before this
  fix has no record: the search then checks the fake-indel genome the index was built from
  (`Genomes/<genome>+<dataset>_INDELS/`) by the same rule, for the PAM the index was built with
  (for a PAM-less index searched for another PAM, such as `NNN_2` serving NRG, the one its
  `.pam_build` records), and skips the chromosome when no window holds a target, under
  `complete-test --chrom` too. Otherwise (a window holds one, so the index is incomplete, or that
  genome is not there) the search stops, at its "Off-targets search" stage, with an ERROR alone,
  where it used to go on through the SNP post-analysis and fail at "Post-analysis SNPs" with the
  engine's message. The ERROR says which, and how to rebuild the index, by what is there, with the
  paths of the working directory, under `complete-test --chrom` too. With the dataset's VCFs in
  `VCFs/<dataset>`: the command `rm -rf ... && crisprme.py build-index-only ...` with the PAM file
  the index was built with (for a PAM-less index, a file of its PAM in `PAMs/` or beside the
  search's PAM file) and, when the fake-indel genome is not there either, the download command for
  a downloaded index. Where that command cannot run, the steps in words: with the fake-indel genome
  there (no such VCFs, or no such PAM file), remove the INDELS index and run the search again,
  which rebuilds it from that genome (after `complete-test --chrom`, run `complete-test` without
  `--chrom` or a `complete-search`, as a run of one chromosome does not rebuild the index for later
  runs); with neither those VCFs nor that genome, the download command for a downloaded index,
  which removes only the INDELS index, so that a download that fails leaves the rest in place, and
  for one you built, putting its VCFs back; with those VCFs but no such PAM file or fake-indel
  genome, the PAM line to write into a PAM file for build-index-only. Measured through the real
  CLI: the TTTV, TTTN and NGCG searches now exit 0, both on an index built with the fix and on one
  built before it, and every result file is the same as that of the same code run on CRISPRitz
  2.9.0's search engine, which has no such refusal (but for timestamps, and the engine version
  `run_manifest.json` records), with bulges, and for TTTV without bulges; for TTTV the result
  tables are also the same as 2.8.0's. A search with no off-target at all (NGCG without bulges
  there) ends as on that engine, with `No off-targets found`, but its folder lacks the all-zero
  CRISPRitz profile tables of the skipped chromosome (`crispritz_prof/fake<chrom>_*`). NRG, NGG and
  NNGRRT searches, NNN searches and `--prune-pam` searches over 3- and 8-nt-flank PAM-less indexes
  give byte-identical results to before, and the indexes build-index-only writes are the same file
  for file, apart from the new record where a sub-index holds no target. `complete-test` on an
  intact NRG index, with and without `--chrom`, gives the same files as before, but for what
  differs between any two of its runs: under `--chrom`, the name of its per-run folder in
  `.command_line.txt`, and at `--thread 2`, the row order of CRISPRitz's raw target files. Each
  route the ERROR gives was followed as given, and led to the same result files as an intact index:
  for an NRG index, and for NRG served by the 3- and 8-nt-flank PAM-less indexes, with a sub-index
  missing or holding no `.bin`, with and without the fake-indel genome, and with and without the
  VCF folder; and from `complete-test --chrom` for an NRG index, once its results folder is
  removed, as it asks, but for those two differences. The download command and putting the VCFs
  back were followed for an NRG index only, the download with its archive served from a local
  folder, not from the hub. A run that succeeds does not reach the new stop. **No published index
  is affected:** in the copies of the published indexes on the build machine, every indel sub-index
  holds a `.bin`, except in the superseded `NRR_3_hg38+hg38_mega` archive (see its entry above),
  whose own indel logs are empty, so a search skips those chromosomes as before. **What to do:**
  nothing for an index built with 2.8.1, or for one built before whose fake-indel genome is still
  in place; otherwise follow the ERROR. Covered by `PostProcess/test_indel_empty_chromosome.py`.
- **A variant search with bulges no longer loses the indel off-targets of a chromosome whose indel
  sub-index is missing** (in 2.8.0 too). Such a chromosome was searched in its fake-indel genome
  without bulges, a fallback meant for searches without bulges: the run exited 0 with no message,
  and the bulged indel off-targets of that chromosome were missing from the report. It happened in
  two ways. (1) A search that rebuilt a missing INDELS index for a PAM-less index serving another
  PAM (`NNN_<N>` serving NRG, or `NNNNNNNN_<N>` under `--prune-pam`) built it with the search's PAM
  file, so it went into `<that PAM>_<N>_<genome>+<dataset>_INDELS` (for example
  `NRG_2_..._INDELS/NNN_2_fake<chr>`), where the search does not look; every later such search did
  the same. (2) An INDELS index copied in part. Measured through the real CLI on a test genome
  (NRG, 4 mismatches, 1 DNA and 1 RNA bulge): way 1 lost 5 of the 2446 rows with alternative
  alignments and 190 of the 191 indel+SNP co-occurrence rows of chr3 (2447 -> 2442 rows on 2.8.0),
  way 2 lost 3 rows with alternative alignments (2446 -> 2443; 2446 -> 2444 on 2.8.0), and the
  integrated results changed with both. Now (1) that rebuild uses the PAM the index was built with
  (from its `.pam_build`, else of the search's guide length), and is byte-identical to the INDELS
  index build-index-only builds, so the search's result files are those of an intact index; and (2)
  a search with bulges stops at a chromosome whose indel log, or fake-indel genome, shows indels but
  which has no sub-index, with an ERROR that says how to rebuild the INDELS index (as above), but
  for a contig with an underscore in its name, which no build gives one (next entry). A search
  without bulges still searches the fake-indel genome, and a chromosome without indels is skipped as
  before. Normal runs are unchanged: a build gives every other chromosome with indels its sub-index,
  as it does in each of the 50 INDELS indexes on the build machine that have their indel logs beside
  them. **Affected:** searches with bulges through a PAM-less index serving another PAM whose INDELS
  index was missing, and searches with an INDELS index copied in part. **What to do:** a job of an
  earlier release was affected by (1) when it allowed bulges, its `log_verbose.txt` shows `Variant
  index present (NNN_...)` (or `NNNNNNNN_...`) for another PAM, and its `log.txt` shows `Indexing
  Indels` `Start` (its `log_verbose.txt` then has no `Indels index present` line; the `Indexing
  INDELs in ...` lines tell nothing, as they may be missing from it): run it again with 2.8.1, and
  remove what it left under the other PAM's name, the `NNN_<N>_fake<chr>` (or
  `NNNNNNNN_<N>_fake<chr>`) directories in `genome_library/<that PAM>_<N>_<genome>+<dataset>_INDELS`,
  with that directory when nothing else is in it. For (2), a search now says which index is
  incomplete; once it is rebuilt, run again the searches made with it. Covered by
  `PostProcess/test_indel_empty_chromosome.py`.
- **A contig with an underscore in its name (`chrUn_KI270302v1`, `chr1_KI270706v1_random`) gets no
  INDELS sub-index, so the indel off-targets there that need a bulge are not searched; a build now
  says so.** This is so on every release, and `docs/INPUT_FORMATS.md` (section 6) does not list such
  contigs as supported: `pool_index_indels.py` takes what follows the last underscore for the
  chromosome, finds no fake-indel genome of that name, and indexes nothing. `build-index-only`, and
  a search that rebuilds a missing INDELS index (in its `log_verbose.txt`), now print one line that
  names the contigs with indels: `No INDELS sub-index for chrUn_KI270302v1: a contig with an
  underscore in its name gets none, so a search does not find the indel off-targets there that need
  a bulge`. Neither fails for want of that sub-index: `build-index-only` exits 0 (a dataset whose
  only indels are on such contigs gets an INDELS index that holds no sub-index) and a search goes on,
  as on 2.8.0. What a search then does there, measured through the real CLI on a test genome with a
  carried deletion on the contig (NRG, 4 mismatches, 1 DNA and 1 RNA bulge), the same on 2.8.0: it
  searches the contig's fake-indel genome without bulges, so a site that aligns with the guide only
  through a bulge on the carried allele is missing from the report, with exit 0 and no message. An
  indel off-target found there without a bulge stops the search at "Post-analysis INDELs", with
  `ValueError: invalid literal for int() with base 10: 'KI270302v1'`. Where that fake-indel genome is
  not there (an index copied without `Genomes/<genome>+<dataset>_INDELS/`), the search stops at
  "Post-analysis SNPs", with `tail: cannot open ...`. Off-targets on the contig that carry none of
  its variants are reported as usual, but one that carries one of its SNPs stops the search at
  "Integrating results", with the same `ValueError`. A contig with SNPs only gets no such line, and a
  search stops there only for such an off-target. So did 2.8.0, but when the contig's VCF file came
  last of the dataset's by name (as on the test genome, which has no chrX), it stopped every search
  of the dataset at "Post-analysis SNPs", with `sed: -e expression #1, char 2: expected \ after ...`.
  **Affected:** variant datasets with indels on such contigs, or with SNPs there that an off-target
  carries. No published index is: the indel logs of the 50 INDELS indexes on the build machine that
  have them beside them name no such contig, nor do the dictionaries in their working directories.
  **What to do:** to have such a contig's indels searched, and the off-targets that carry its SNPs
  reported, rename it without the underscore in its FASTA (file and header), in the VCF of each
  dataset with records on it (file and records) and in any annotation BED that names it. What was
  built under the old name is then out of date, and build-index-only keeps what it finds: remove each
  reference index of that genome (`genome_library/<PAM>_<N>_<genome>`) and what was built of each
  such dataset (`rm -rf genome_library/<PAM>_<N>_<genome>+<dataset>
  genome_library/<PAM>_<N>_<genome>+<dataset>_INDELS Genomes/<genome>+<dataset>
  Genomes/<genome>+<dataset>_INDELS Dictionaries/dictionaries_<dataset>
  Dictionaries/log_indels_<dataset> Dictionaries/registry_<dataset> Dictionaries/genotypes_<dataset>
  Dictionaries/indel_genotypes_<dataset>`), then build them again with build-index-only, with
  `--vcf` for each such dataset. A dataset without records on the contig needs nothing more.
  Measured on the test genome, the contig renamed `chrUnKI270302v1`: it got its sub-index, the
  search reported the bulged site and the off-target that carries its SNP, and the searches with that
  dataset, with another without records on the contig and without `--vcf` gave the same result files
  as on a build that named the contig so from the start (the other dataset's index keeps the old
  name, which shows only in the name of one link under `.binview/` in its search folder). With
  nothing removed, build-index-only kept everything (`... already present`) and the search stopped at
  "Post-analysis SNPs", with `tail: cannot open ...`. With the reference index kept, the searches
  without `--vcf` or with the other dataset missed the contig's off-targets, with exit 0; with the
  dictionaries kept, the report counted the contig's SNPs twice; with the annotation BED unchanged,
  the contig's off-targets got no annotation from it. Covered by
  `PostProcess/test_indel_empty_chromosome.py`.

- **Tests that failed where nothing was wrong** (contributors; no search or report changes).
  `test_build_index_only_atomic`'s setgid test errored in any unprivileged Apptainer run, where
  `os.getgroups()` gives 65534 for every group the user namespace does not map: it now skips there,
  saying so. `test_generate_report.TestAssemblyExtraColumns` failed 3 of its tests when a combined
  report had been built before it in the same process, as under `python -m unittest discover`: it
  no longer depends on that. `test_complete_search_flags` and `test_post_process_tempdir` failed on
  a read-only code directory such as a SIF: they now pass there, and the first no longer leaves the
  data folders beside the code on a writable install.

- **A 0-bulge variant search on a downloaded index no longer loses every SNP-path variant row.**
  With `--bDNA 0 --bRNA 0` the variant search scanned `Genomes/<genome>+<dataset>/`, which a
  download does not ship. The engine printed `ERROR! ... is not a directory.` on stdout and exited
  0, so the run went on with the reference and indel rows alone, wrote a full report, and exited 0
  with an empty error log. **Affected:** every such search of a downloaded index without the
  enriched genome, on the CLI and in the web form's Advanced panel, in 2.8.0 and back to at least
  2.3.3 (searches with bulges, and installs with the enriched genome, were right). **What to do:**
  run those searches again. Measured on hg38 with the default index (TRAC guide, 4 mismatches, NRG,
  per-sample): 483 rows before, 722 after, which for this guide is byte-identical to a scan of the
  enriched genome. The 240 new sites are all variant sites, and one site listed before is now
  reported 1 nt over, at a variant alignment that scores higher; sites found only in the variant
  genome go from 80 to 319; sites at CFD >= 0.5 from 7 to 11, >= 0.2 from 33 to 50, >= 0.05 from
  156 to 233; and 207 of the sites already listed change too (a variant alignment that scores
  higher, or another motif counted). The search now takes the installed variant index when any
  chromosome's enriched FASTA is missing, with the same `-var`, `--max-edits` and `--prune-pam` a
  search with bulges passes; with the whole enriched genome in place it scans it, as before. The
  index has the limit every index has at contig ends and `N` runs (below): for a site whose guide
  lies within N − 1 nt of one (2 nt for the published indexes), the scan reports the variant
  version and its carriers, and a search through the index only the reference version, from the
  scan of the reference genome, when that is within the mismatches asked.
- **A search the engine never ran now fails the run.** `crispritz.py` says what stops it before it
  searches on stdout and exits 0, so a search that never ran passed for one that found nothing.
  After each reference and variant search, the run now stops with an ERROR when the targets file is
  missing. A search that finds nothing writes a file with its header alone, and still ends in an
  empty result with exit 0.
- **A search with bulges no longer ends empty when its library cannot be written to and lacks the
  index it needs.** On a read-only mount, without write permission or with no inode left, the failed
  lock read as "another run built it", so the search went on with a folder that is not there: the
  engine said so on stdout and exited 0, and the run ended `No off-targets found ... completed
  successfully` (web: "Finished: no off-targets were found"), or, with the reference index in place
  and the variant index short, reported the reference and indel rows alone. **Affected:** every
  such search, in 2.8.0 too. It now stops with one ERROR that names the index and the library and
  says what to do, shown on the web job's banner. A library that holds the right index still serves
  the search, byte-identically, and a 0-bulge search, which opens no index there, still runs.
- **A guide that does not fit an index's stored window is no longer searched on it.** An index name
  carries no guide length, and the engine searches any guide: past what the index stores, it
  reports wrong alignments or loses sites at exit 0, or, on a site planted at a contig start, stops
  with `Non-numeric start coordinate`. A 20-nt search at default flags builds `<PAM>_2`, and the next
  23-nt search took it: on real chr22, 181 rows against 1003, the on-target no longer a perfect
  match. On the web, the same, with no message. `build-index-only` with a 23-nt PAM file over a 20-nt
  index said "already present" and rewrote `.pam_build` with the wrong geometry. **Affected:** a
  search of a guide longer than its index was built for, in 2.8.0 too; every published index is
  20-nt, so a 20-nt search is not (nothing changes for it), a 21-nt one at up to 1 bulge of each
  type on an N=3 index is not, and any longer one is. **What to do:** run those searches again;
  they build their own index, or say how to clear the way. The length comes from the index's own
  `.bin` header, so no index needs rebuilding. An index a newer CRISPRitz built, in the format
  CRISPRitz 2.9.2 and later write (index format 2, whose files open with a magic and the format
  version), holds no length this release reads: a search that takes one, found or built with such a
  CRISPRitz installed, stops with one ERROR that says what it is and what to do (use a CRISPRme that
  reads index format 2, or install CRISPRitz 2.9.1 and build the index again), and so does
  `build-index-only` with one in place that it would keep (the reference, the variant or the INDELS
  index), or one the installed CRISPRitz writes. Measured through the real CLI with that CRISPRitz
  built into the image, they had read its format version as the guide length ("built for a 2-nt
  guide") and its magic as a leaf count ("not a tree ..., as when the disk fills up"); with
  CRISPRitz 2.9.1 the same runs give the same tables. No 2.8.1 install pulls such a CRISPRitz:
  the image and `install_from_source.sh` pin 2.9.1, and the Bioconda recipe `>=2.9.1,<2.9.2`. A search takes an index only where built + N >= guide +
  bDNA + (1 if bRNA > 0), measured through the real CLI on 246 cells: every cell inside is
  byte-identical to a dedicated index, every cell outside differs. When an index of the same name
  is in the way it stops with one ERROR naming the index, both lengths and what to do; the index is
  never removed. An index built for this very guide is now preferred to one that merely fits, so a
  20-nt search beside a 23-nt `NGG_2` and a 20-nt `NGG_3` takes `NGG_3`. `build-index-only` stops
  the same way, and leaves the record of an index built for another guide. The web form's bulge
  caps and PAM list follow the same rule, and two PAM files that read the same show their guide
  length ("Cas12a · TTTV (23 nt)").
- **A guide longer than its PAM file's spacer is refused.** The search kept the spacer's length of
  it and dropped the rest with no message: a 23-nt guide with `20bp-NGG` was searched without its
  last 3 nt (2 rows against 35, and none at 0 bulges, at exit 0), under the full guide's name. The
  pre-flight now says which bases would go and what to do. Padding with extra `N`s drops nothing
  and stays accepted. CLI `--guide` only: the web form and `--sequence` never pass such a guide.
- **A search that enriches a dataset itself no longer loses targets that need an indel and a SNP
  beside it, and no longer keeps a blind INDELS index.** Only `build-index-only` put the SNP codes
  on the fake-indel genome. A search that found the dataset's VCFs and no index for its PAM or
  bulges (a download plus `--what vcf`, or a renamed genome folder), and the web's first 0-bulge
  search of a dataset that has only its VCFs, enriched the genome without them, so a cis SNP+indel
  site read 2 mismatches, CFD 0.096, listing a carrier that does not hold both, against 1 mismatch,
  CFD 0.353 on a built index; the INDELS index stayed in the library, so every later run gave the
  same, and `build-index-only` said "already present". Exit 0, no message. **Affected:** every such
  search since 2.5.0. Now the search script overlays the codes before the fake-indel genome goes
  into place, and again before it builds an INDELS index from one that is there, and writes the
  phased indel genotype store where it enriches. Measured on the walk genome: the on-demand search
  is byte-identical to a search of a built index, in all 41 result files. The first web search gets
  the same row, carrier and scores (it needs the indel track's fix, in this release, to resolve the
  codes without tiers); it has no registry, so its report says no co-occurrence table is written
  rather than "unaffected", and the CLI warning says the same (a report made again from a copy of
  the results away from the install, where that cannot be told, keeps "unaffected" for a
  population-level run, as before). **What to do:** an INDELS index built by such a search stays
  blind until it is rebuilt. Run `build-index-only` with the dataset's VCFs and
  your PAM: it now codes a fake-indel genome it finds without codes, removes the INDELS indexes of
  every PAM and budget of that dataset built before the codes, says which, and builds its own (a
  later search rebuilds the others). A genotyped dataset with no `Dictionaries/indel_genotypes_<vcf>/`
  (an index built before 2.5.0) now gets a `WARNING` that says so and what to run.
- **A downloaded variant index asked for a PAM or bulge budget it does not hold now says so.**
  The search tried to enrich a dataset with no VCFs, and failed in `mv: cannot stat ...` four times
  and `Genome enrichment failed`, after a pre-flight that printed `[OK] ... precomputed variant index
  ... present`, leaving empty folders; the web form promised that a first search would prepare the
  genome, and its job ended "please remove it and try to submit again". This is likely the first
  slip on the default index (searching `NRG_3_hg38+hg38_HGDP1kGP` with NGG), and on a K=8 index
  without `--prune-pam`. **Affected:** a search with no index for its PAM or bulges and neither the
  dataset's VCFs nor its enriched genome installed, in 2.8.0 too. It now stops before it does
  anything, on the CLI before the pre-flight's `[OK]` and on the web job's banner, with one ERROR that
  names the genome, dataset, PAM, bulges and guide length asked for, the variant indexes installed,
  and what to do: search with the bulges an index of this PAM holds, `--prune-pam --index-path
  genome_library` where a wider all-N index serves it, or `download` or `build-index-only` another
  index. Web serving of a wider all-N index is not new here: the web still needs an all-N index of
  exactly the PAM's width. An install with the enriched genome (the build-inputs kit) or the VCFs
  still builds the index and is byte-identical to a dedicated one. The README no longer says a
  PAM-less index must be searched from the CLI: only a wider one must.
- **With no `--bDNA`/`--bRNA`, a search no longer becomes a 0-bulge search with no message.** The
  default of 1 bulge of each type is capped by the indexes a search can reach, but that cap looked
  only at the working directory's `genome_library/` and `Genomes/<name>`. A library at
  `--index-path` (variant, K=8 with `--prune-pam`), or a `--genome` folder elsewhere (the
  shared-mount recipe), gave a cap of 0, and the run was byte-identical to a 0-bulge search: 33 rows
  against 38 with bulges, with a site that needs a bulge reported at a worse alignment or not at all
  (2.8.0 too). **What to do:** run those searches again, or pass the bulges. The cap now reads
  `--index-path` and the `--genome` folder given, so these searches take their 1 bulge, and where no
  usable index holds bulges (K=8 without `--prune-pam`, an index of another PAM) a `WARNING` says
  the search runs with none, and what to pass.
- **`complete-test` works on any index you installed, and no longer breaks when the K=8 index sits
  beside the default.** Its smoke wrote the example guide and a 3' PAM from the index's name, so on
  a PAM wider than 3 nt it stopped with `guide ... is 23 nt but the PAM expects 28 ... Fix: append 8
  'N'`, about a file it rewrites each run; it took the first name in sorted order, so
  `NNNNNNNN_3_hg38` shadowed `NRG_3_hg38`, on the install `DOCKER_QUICKSTART` describes; and on a 5'
  index it searched the wrong side, which under `--chrom` read `PASSED ... holds none of its
  off-targets` with sites there. Each failed run also left a PAM file such as
  `PAMs/20bp-TTTV-SpCas9.txt`, which the web then offered as a nuclease. **Affected:** the
  documented self-test on a K=8, SaCas9, Cas12a or other non-SpCas9-class index, in 2.8.0 too; a
  leftover `PAMs/20bp-<motif>-SpCas9.txt` of such a motif can be removed. It now takes a 3' index of
  a 3-nt PAM first, and an all-N index wider than 3 nt last; searches a wider 3' all-N index for NRG
  with `--prune-pam`, byte-identical to a dedicated NRG index (measured on the synthetic genome,
  and on the published K=8 indexes on chr22); and searches any other for its own PAM, on the side
  its `.pam_build` records (3' without one; for a dedicated index, what the PAM files of its motif
  in `PAMs/` say), with the example guide padded for it. It writes nothing into `PAMs/`: it uses the
  file there that holds the line it needs, or a hidden one for the run. With another nuclease's PAM
  an empty result on the whole genome passes too, as it does on one chromosome. An index whose side
  cannot be told stops in one line. Results on NGG, NRG, NNN and a 2-nt PAM are unchanged.
- **A variant search on a genotyped index without `--samplesID` no longer ends in a `KeyError` after
  the whole search.** The help marks the flag optional and the run warned "using an empty sample
  set", a case meant for sites-only panels; on a genotyped index the rows name carriers, and
  `process_summaries.py` looked each up in an empty table at "Creating images", then deleted the
  results: 65 to 78 minutes on hg38 for a `KeyError`. An empty or a partial list on a folder with no
  VCFs did the same, and so did `complete-test` with a sample list under another name (2.8.0 too).
  **What to do:** run those searches again. Without the flag the search now uses
  `samplesIDs/<dataset>.samplesID.txt` for each dataset that has one, which an index download
  installs, and says so: every result file but its own list `.list_samplesID.txt` is byte-identical
  to passing that list, in both analysis modes. With no such file the search still ends with the
  same `integrated_results`, with empty by-sample and population tables, and the warning says so.
  A carrier a partial list does not name has no row in those tables.
- **`build-index-only` records the folder an index of a genome outside `Genomes/` holds, and a
  Direct URL download no longer replaces a genome something is built on.** A search takes a
  genome's index by the folder's name alone. `complete-search` records, in an index it builds of a
  folder outside `Genomes/`, which folder it holds (`.genome_source`); `build-index-only` did not.
  So after `build-index-only --genome projA/ref`, a search of another folder named `ref` reported
  the results of `projA/ref`, byte for byte, at exit 0; `build-index-only` of a folder named like
  one in `Genomes/` built that one's index from it, which every search of the `Genomes/` folder
  then took; a recorded folder whose FASTA files had changed was "already present"; and the search
  of a personal-assembly haplotype by its own path (`Assemblies/<individual>/<haplotype>/genome`)
  was refused on the index `build-index-only` had just built for it, which it had said would be
  reused. `download --what genome --source url`, the Settings page's Direct URL, put another
  genome's FASTA files under an installed name and kept its indexes, which every search then used,
  with the old genome's sequences and positions. **Affected:** `build-index-only` of a folder
  outside `Genomes/` and a Direct URL download over a genome with an index, in 2.8.0 too; the
  refused haplotype search is new in 2.8.1. **What to do:** a search run on such an index, or on a
  genome downloaded over another, searched the other folder's sequence: remove that index and run
  it again. `build-index-only` now records the folder, refuses one named like a folder in
  `Genomes/` or like another folder an index records, and builds an index again when its folder's
  FASTA files have changed (`Removing index ...`), as `complete-search` does, with the same
  messages. Of a folder in `Genomes/` it records nothing, as before, so a downloaded index, and a
  genome renamed together with its indexes, are served as before. A Direct URL download under the
  name of a genome with an index or a variant genome installed is refused before anything is
  fetched, by the rule a Settings upload has (remove them, or use another name), and the Settings
  page says so at once. `--source ucsc` and the HuggingFace download give the same assembly by
  name, and are not refused.
- **A variant search reads the variant index at `--index-path`.** `--index-path` served the
  reference index alone: the variant index and its INDELS index were looked for in the working
  directory's `genome_library/` only, so a variant search of a complete library kept elsewhere
  (a shared, read-only install) stopped with `mv: cannot stat` and `Genome enrichment failed`
  when the dataset's VCFs were absent, and with them it enriched the genome and built a second
  variant index in the working directory, which every later run there took, also when the one at
  `--index-path` was newer. **Affected:** `complete-search --vcf --index-path <library>` of a
  library other than the working directory's, in 2.8.0 too; the web passes no `--index-path`.
  **What to do:** a variant index such a run built in the working directory can be removed. The
  variant index, with its INDELS index beside it, is now read from the `--index-path` library first
  and then from the working directory's, and the run says which library it read
  (`Variant index library: ...` in `log_verbose.txt`). Measured on the synthetic genome: a library
  elsewhere with no VCFs here, the same with the VCFs here, a K=8 library with `--prune-pam`, and
  a stale index of the same name in the working directory are each byte-identical to the search
  with that library in place, and build nothing. A search builds no index in an `--index-path`
  library: a variant index there without its INDELS index stops the run with a message.
  Dictionaries, sample lists and the genome are still read from the working directory, and a
  search with the library in the working directory, with or without `--index-path`, is unchanged.
- **A search refuses an index that lacks a chromosome's trees, instead of losing that
  chromosome's sites.** A search took an index holding one `.bin` for a whole one: a partial copy,
  a build that an earlier release left stopped between chromosomes, or an index of a genome folder
  that gained a FASTA since, gave no row on the missing chromosome, at exit 0 and with no message,
  on the CLI and the web, and `build-index-only` said "already present". Measured on the synthetic
  genome: a reference index without chr2's tree gave 6 rows instead of 7, a variant index without
  chr1's another result, and a FASTA added after the build was not searched. **Affected:** searches
  of such an index, in 2.8.0 too; a stock install is not (every index on the lab's hg38 install, 32
  reference and variant indexes of NRG, NGG, NRR, NNN and K=8, holds every tree). **What to do:**
  nothing, unless a search now stops on an index: remove it and build it again, or download it
  again, as the message says. Before it opens an index (with bulges, or for a variant search
  without bulges and without the whole enriched genome), the search now checks that it holds the
  trees of every FASTA of the genome folder, and a variant index those of every chromosome of its
  dataset, and stops naming the FASTAs that lack them; `build-index-only` does the same before it
  says "already present". A FASTA with no site of the index's PAM (all N, shorter than a window, no
  PAM) has no tree in a healthy index and is not counted, by the engine's own rule for a site, and
  neither is a variant chromosome the genome folder has no FASTA of. A gap in a chromosome's
  numbered trees, and a full last tree of a chromosome that holds more sites, count as missing
  trees too; a chromosome's last trees lost after a tree that is not full cannot be told from the
  files. The check reads the first line of each FASTA, and a FASTA in full only where it has no
  tree or a full last tree: under a second on hg38.
- **An install without the genotype store runs the population-level analysis, rather than a
  per-sample one that loses off-targets.** On a phased dataset the CLI chose the per-sample
  analysis from the registry's data type alone, so after `download --what index --no-genotypes`,
  or a download whose genotype store did not come, it ran per-sample with no genotypes to read:
  it joined no two SNPs of one site, dropped the off-targets that only two SNPs of a sample
  together reach, and still printed "CONFIRMED cis phasing + named carrier samples". `--per-sample`
  did the same. Measured on the synthetic genome with a site whose PAM only two cis SNPs make (1
  mismatch, CFD 0.6, carrier S4 on a full install): the no-store default reported it at a 2-mismatch
  bulged alignment, CFD 0.095. **Affected:** CLI searches of such an install, in 2.8.0 too; the web
  already offers population-level alone there. **What to do:** run them again, or install the store
  (`download --what index` without `--no-genotypes`) for carriers. A dataset with a registry and
  neither a genotype store with anything in it nor the classic per-sample dictionaries now runs
  population-level, by default and under `--per-sample`, with one `WARNING` on stdout that names
  the dataset and the download. On the synthetic genome the no-store default is then byte-identical
  to its `--population-level` run and reports that site at 1 mismatch, CFD 0.6, with no carriers; it
  lists the same sites, at the same CFD and with the same variants, as a full install's
  `--population-level` run, and a row of SNPs names no carrier. Where an indel and a SNP make a site
  together, its row names both and lists every carrier of the indel, S4 and S5, as no genotype says
  which of them has the SNP too (PUTATIVE in the SNP+indel companion), where a full install lists S4
  alone, whose haplotype holds both (CONFIRMED). A full install, and one with the classic
  dictionaries, are unchanged. The download help, the README, docs/PRECOMPUTED_INDEXES.md and
  docs/TROUBLESHOOTING.md say what such an install runs. A sites-only dataset, such as `hg38_mega`,
  has no genotypes at all, and so no store to install: it is not one of these, and leaves the mode
  of the datasets beside it as it is (a phased one stays per-sample); its own rows are the
  population-level analysis's in any mode (the entry on sites-only datasets).
- **An index is taken only for a search on the side of the guide it was built for, a dedicated
  one too, and an all-N index that records no side is taken for a 3' PAM only at the published
  widths.** 2.8.1 takes an all-N index of a 3' PAM's width, and one with no `.pam_build` for a 3'
  build. A search before 2.8.1 records no side, so after a 5' all-N search (`23bp-NNNN-NO-PAM`,
  which builds `NNNN_2_<genome>`) a 3' search of that width (`NGCG`) read the 5' index: on the
  synthetic genome it found no site against 2 on a dedicated index, which 2.8.0 built. This is new
  in 2.8.1. The side check also covered all-N indexes alone, while a dedicated index is named
  after its PAM by PAM files of both sides (`N...NTTTV 4` and the 5' `TTTV-Cas12a` both build
  `TTTV_<N>_<genome>`): a 5' TTTV search of a 3' build reported nothing, or a site that is in no
  chromosome, at exit 0, as in 2.8.0, and `build-index-only` with the other side's file recorded
  that side over it. **Affected:** a search beside an all-N index of a width other than 3 and 8
  that a search before 2.8.1 built, and a search beside a dedicated index built from the other
  side's PAM file; no published index and no shipped PAM file. **What to do:** run those searches
  again. Now every index's recorded side must be the search's side, and a search records the side
  of every index it builds, dedicated ones too (build-index-only always did). An all-N index with no
  record serves a 3' PAM at widths 3 and 8 (the published `NNN_3` and the K=8 archive, which has
  no `.pam_build`) or under the search PAM's own name, as before; at any other width the search
  builds its dedicated index, as 2.8.0 did, and under `--index-path` it stops and says why. A
  dedicated index with no record is used as before. Where the index of the build name is in the
  way the search stops with a message, and `build-index-only` refuses another side's PAM file over
  a recorded index, and a 3' file over an unrecorded all-N index of another width (a 5' file is
  recorded, as the messages say to do). Measured on the synthetic genome: the NGCG search after the
  5' NNNN search, and the 5' TTTV search beside a 3' `TTTV_2` and a 5' `TTTV_3`, now equal a
  dedicated index; NRG on an unrecorded `NNN_3`, and on an unrecorded K=8 with `--prune-pam`, is
  unchanged. A dedicated index built for the other side's PAM by a search before 2.8.1 records
  nothing and cannot be told apart: remove it if you built one from such a PAM file.
- **A search under `--prune-pam` warns of an all-N index built by CRISPRme 2.8.0 or earlier.**
  CRISPRitz before 2.9.1 dropped every target whose stored PAM/flank region held an `N`. Searched
  for a PAM narrower than its flank, which 2.8.1 newly allows, such an index misses the sites
  whose flank holds an `N` past the bases the PAM covers, at exit 0 (the review measured 3 of 36
  rows on its synthetic genome, and 2.6% of the indel rows on chr22, none above CFD 0.2; on 2.8.0
  such an index could serve only an all-`N` search of its own width, where nothing is lost). The
  index records nothing of the engine that built it, but its trees do: an index built since stores
  an `N` in the flank of a target beside one, and no earlier build does. Measured on the lab's
  hg38 indexes: the `NNN_3` variant and INDELS indexes of the 2.8.0 install hold none, and the
  rebuilt `NNN_3`, the published K=8 and the final K=8 builds do. **Affected:** a K=8 or `NNN_3`
  index you built or downloaded before 2.8.1 (the published replacements are not), searched with
  `--prune-pam` for a narrower PAM. **What to do:** remove such an index and build it again, or
  download it again; `build-index-only` keeps an index it finds in place. The search now reads the
  trees of the index it takes when its flank is wider than the PAM (the smallest tree of a contig
  whose sequence holds an `N`, and of the INDELS index the smallest one of several indel windows)
  and prints a `WARNING` on stdout, also written to the run's `Params.txt`, when it finds no
  `N`; it does not stop the search. An index of the PAM's width is not read, and nothing else
  changes.
- **A working folder the run cannot write to stops it in one line, not a traceback.** Run from a
  read-only folder (a `:ro` mount, no write permission), `complete-search`, `assembly-search` and
  `build-index-only` ended in a raw `OSError` traceback from creating `Genomes/`, the output
  folder or `genome_library/`, and `crisprme.py` with no arguments printed one instead of its help.
  **Affected:** those runs only, in 2.8.0 too; nothing was written or lost. They now stop with
  `Error: cannot create <folder>: <reason>. Run CRISPRme from a working folder you can write to.`,
  and the help prints. A read-only folder that already holds every CRISPRme folder, searched with
  an `--output` elsewhere, runs as before.

- **An indel off-target near a SNP was reported with SNP alleles its carriers do not have, and with
  PAMs the search never matched.** Since 2.5.0 the build writes the IUPAC code of every SNP onto the
  fake-indel genome the indel search runs on, and the search engine matches a code when any of its
  alleles fits, so one raw indel target stands for every combination of the SNP alleles around the
  indel. The indel post-analysis then turned each code into one base, column by column, without
  looking at any genotype: the guide's own base when it was one of the code's alleles, otherwise the
  code's first allele. A row therefore paired one individual's indel with SNP alleles that only
  other individuals carry, scored as if real, under the indel's carriers: on the default HGDP + 1000
  Genomes index, guide `ACTGAAATCTGTAAGCAGGC` (NRG, 4 mismatches + 1 DNA + 1 RNA bulge) reported
  chr18:12386282 at CFD 0.708, fifth in the report's top-1000 table and 18th in the recommended
  validation panel, as "1 cis carrier": NA19072, who is homozygous reference at the SNP the
  displayed sequence uses (its only carrier, NA20541, does not carry the deletion); on NA19072's
  real haplotype the site is 5 mismatches + 1 bulge, past the search's limit. Its mismatch counts
  were understated the same way. And a code at a PAM position always read as its first allele: an R
  (A/G) at NRG's last base was shown as A, a PAM the search never matched, with a CFD of about 0
  (1,088 rows of that search's highest-CFD block). On 9,255 of its 13,622 highest-CFD indel rows no
  listed carrier's real haplotype, built from the phased VCF, holds the reported sequence, mostly
  for this reason (the next two entries and METHODS §8 cover the others). Each carrier haplotype of
  the indel now gets its own allele at every code: the SNP alt it carries, else the reference base,
  several alts on one VCF line each read against its own allele index. Haplotypes left with the same
  sequence form one row that lists only their individuals and names the SNP alts they hold next to
  the indel (`Variant_info`, rsID, MAF), with its mismatches recounted, its CFD, CRISPR-Bulge and
  risk scores computed on that sequence, and its PAM creation flagged from it; a sequence whose PAM
  does not satisfy the searched motif, or that is past `--mm` or `--max-total-edits` (now passed to
  the indel post-analysis), is dropped, so a raw target no individual has gives no row. A row's
  carriers stay on its sequence through the merge of a cluster's rows, which would otherwise add
  those of another alignment of the site naming the same variants; so do those of a row of an
  equal-length multi-base record (an MNV, such as AC>TG), which the search treats as an indel. An
  individual whose genotypes cannot put an allele on the indel's haplotype (an unphased call, a
  missing allele, no phased indel genotype, a haploid call against a diploid one; every carrier of
  an MNV, which the phased indel genotype store leaves out) gets the strongest target its own
  alleles allow, and is never listed for an allele it does not carry; with no genotypes at all (a
  sites-only panel, `hg38_mega`), the row holds the strongest target the codes allow (its PAM
  always one the motif allows) under the carriers the
  indel log lists, as before. Both are PUTATIVE in the SNP+indel co-occurrence companion
  (`*.indel_snp_cooc.tsv`), which now lists the SNP alts the indel post-analysis's rows require, a
  SNP that creates the PAM included, with those rows' carriers (CONFIRMED when each was resolved on
  its phased haplotype), and no longer a SNP set no carrier's haplotype holds. The companion is
  written before the merge picks each cluster's alignments, one line per engine alignment, required
  SNP set and phase (an alignment that needs no SNP writes no line), so a population-level run,
  which writes no alternative alignments, can have lines with no row in its tables. A classic
  dictionary install (an
  index built without `--samplesID`, as the web Settings page built them before this release, so
  with no Tier-1 genotype store) reads the genotypes from the per-sample SNP dictionary: there,
  the codes used to stay in the rows unresolved, scoring CFD 0, so the real SNP+indel targets were
  lost. With `CRISPRME_INDEL_SNP=0` at search time each code reads as the reference base, as on a
  fake-indel genome built without the overlay. A target with no code (every target of a fake-indel
  genome built without the overlay) that holds its indel, as the entry "An indel row could hold no
  base of its indel" defines it, is not changed by this fix. **Affected:** every search since
  2.5.0 on an index that carries the overlay, which every published variant index and every index
  `build-index-only` builds do: from the web or the command line, per-sample and population-level
  (the indel post-analysis does not depend on the mode), with any PAM. A search that enriched its
  dataset on demand (`CRISPRME_ALLOW_ONDEMAND_BUILD=1`, as the benchmark mode of `complete-test`
  does) built its fake-indel genome without the overlay, so no code reached its post-analysis
  (since 2.8.1 it has the overlay: the entry on a search that enriches a dataset itself). Under a
  PAM whose motif allows the base the misreading produced (NRR allows A at its last position) the
  PAM stayed legal while the CFD collapsed, so nothing showed. Reference and SNP-only off-targets
  are not affected, though a cluster whose indel candidate goes away shows its next best in the
  results and its `Other_motifs` count changes. Measured on the search above, rerun genome-wide
  with the fixes of this entry and the next two: its highest-CFD indel rows went from 13,622 to
  5,047, of which 5,037 hold their sequence on a listed carrier's real haplotype, read literally
  from the phased VCF, and every one of those spans its indel; the other 10 hold a SNP at a split
  multi-allelic site, which the enriched genome and its dictionaries read as reference (METHODS
  §8), as does one of the 103 carriers of one more row; no ALT row shows a PAM NRG does not allow
  (3,581 over the table's three blocks before); chr18:12386282 is now the SNP row of its real
  carrier, NA20541, at CFD 0.14, out of the top-1000 table and the panel; that table lost 66 indel
  rows and gained 2 (chr5:170503088 and chr10:103001704), from 88 to 24, the recommended panel
  went from 259 to 234 sites, the CFD >= 0.5 tier from 67 to 57, the CRISPR-Bulge sensitive tier
  from 162 to 156 and the <= 2 mismatches + bulges tier from 9 to 7; the SNP+indel companion went
  from 590 to 336 lines, all CONFIRMED and the same in both analysis modes; all 755,576 reference
  and SNP-only candidates are unchanged, and so are the two perfect matches and the
  multiple-perfect-match banner. HPRC is the only published index with MNVs (chr22: 9,079 of its
  195,813 indel-search records); the search above on HPRC's chr22 lists 8 MNV row blocks per
  block, and the MNV part of the merge fix changes none of their carriers. The search takes as
  long as before and peaks at the same memory, its search stage's; an indel post-analysis worker
  holds about 2% more. **What to do:** run such searches again; results of earlier releases are
  corrected only by running the search again. Covered by
  `PostProcess/test_indel_haplotype_resolution.py`, `PostProcess/test_indel_overlaid_rows.py`,
  `PostProcess/test_representative_tiebreak.py`, the synthetic SNP+indel oracle through the real
  CLI (`test/indel_snp_oracle`, run by `validate-benchmarks.yml`) and a release gate,
  `scripts/check_alt_pam.py` (no ALT row may show a PAM the searched motif does not allow, and no
  REF or ALT target of any block may hold an N, an assembly gap of the genome), run on the chr22
  benchmark outputs.
- **An individual whose haplotype carries a second indel that changes an indel off-target was
  listed for the sequence of the first indel.** The fake-indel genome holds one indel per
  window, so such a haplotype does not have the window's sequence; on the synthetic oracle a
  sample carrying two deletions on one haplotype was listed on both windows' rows, for
  sequences neither of its haplotypes has. Whether a carrier whose haplotype holds a second
  indel inside the target has the row's sequence is read on its bases: the reference around the
  target is written with every indel of the phased indel store the haplotype carries there and
  its own SNP alleles, and the carrier is listed when the target's bases are on it at the
  target's place, from the target's first base on or up to its last, through the indel (not in
  a stretch that another of its variants lengthened, pushing the indel out of it). In a tandem
  repeat a unit gained or lost at the target's edge leaves the bases as they are (the repeat
  puts the same bases back), so such a carrier stays listed; one whose second indel changes
  them does not, nor one whose bases cannot be read either way: each way meets an unphased or
  missing SNP call, an unphased indel that does not itself change the target, or two of its
  variants that overlap, two records of one base: two other indels
  whose REFs share a base (any two at one position do, even a duplication and the deletion of
  the same bases, which together would leave the reference), or a SNP on a base of the second
  indel's REF. A reading from the first base on meets no variant upstream of it, one up to the
  last base none downstream. A carrier whose second indel inside the target has an unphased
  call cannot be tied to a haplotype and stays listed, PUTATIVE, as every carrier on an
  unphased panel is, even when another, phased second indel on its indel haplotype changes
  the target. Nor is one listed whose second indel, on the same phased slot,
  overlaps the first at another position (one complex allele that the VCF splits into
  overlapping records). A variant only on bases the indel deletes changes nothing. Another
  allele at the indel's own position, an indel or a SNP, is an alternative to it (a haplotype
  holding both would be one record), so a slot phased with both is a phasing artefact: on chr22
  of the HGDP + 1000 Genomes panel, two indels at one position share a slot for 40,679 carrier
  pairs against 2,463,324 on opposite slots, a SNP and an indel for 2,404 against 167,951. And
  an unphased carrier of two overlapping records is a multi-allelic heterozygote, one allele
  per haplotype. All of these stay listed. This needs the phased indel genotype store, which
  the build writes with the SNP overlay; a row left with no carrier is dropped. Its own target,
  which needs both indels, is still not searched (METHODS §8). On the search above, 693 targets
  with no SNP code lost such carriers. On chr22 of that panel (per sample, five guides),
  checked against haplotypes built from the phased VCF: of the 7,046 carrier listings the rule
  takes off the integrated results' highest-CFD block (96 rows are left with none, and
  dropped), 7,043 are of a haplotype that lacks the row's sequence within 40 bases of it, 2 of
  one that has it a few bases away without the indel (a repeat's copy, a target of its own) and
  1 of a slot with two overlapping records; no carrier left on an indel row lacks the row's
  sequence because of a second indel.
- **An indel row could hold no base of its indel.** The engine reports every target on a fake-indel
  window, also one wholly in a flank, whose sequence is plain reference (or SNP) sequence that needs
  no indel. The post-analysis computed a row's Start with no shift for the indel and kept the row when
  that range met the indel's, so a target in the downstream flank of a deletion passed: a row with
  the indel's name and carriers, at a coordinate the indel shifts, that could take the real row's
  place in its cluster. On the search above, the top-1000 table showed at rank 628 chr1:69462019 as a
  2-carrier off-target of a deletion and a SNP, hiding the SNP row chr1:69462021, chr1_69462039_A_G,
  with its 3,459 carriers, so a common off-target read as a rare one (it is now at rank 588), and
  at rank 983 chr8:28788278, the sequence of the reference row chr8:28788272 reported again 6 bp off.
  A raw target now has to hold a base the ALT adds or replaces, or the two bases on either side of the
  deleted ones; one wholly inside a long insertion does, and stays. **Affected:** every search with a
  variant dataset that has indels, in every release, on any index, with or without the overlay and
  with `CRISPRME_INDEL_SNP=0` too. No off-target goes with these rows: on the search above, each of the
  1,566 distinct rows this removes has a reference or SNP row at its site that holds its sequence
  (1,560) or names the same SNP alts (6). **What to do:** run such searches again. Covered by the
  same tests.
- **An indel off-target with an RNA bulge was reported one base early, and the reference sequence
  shown for one with both bulge types was a base off.** For an indel row whose bulges are all RNA
  bulges, the indel post-analysis took the search engine's cluster position for the row's start on
  the + strand (on the - strand with a 5' PAM such as Cas12a's), so its `Start_coordinate` was one
  base per RNA bulge before its first aligned base, where the reference and SNP rows of the same
  alignment start, and its variant's position in `Variant_info_spacer+PAM` was off by as much. The
  reference sequence of an indel row (`Aligned_protospacer+PAM_REF`) was read with one base too many
  per RNA bulge and was given its gaps only on a row whose bulges are all RNA bulges: a row with an
  RNA and a DNA bulge (`RNA,DNA`) showed it without the gap and one base too long, out of register
  with the guide from the RNA bulge on, and with a 5' PAM an RNA-bulge row's lost its first PAM
  base. The columns computed from it followed: the REF seed and non-seed mismatches + bulges,
  `CFD_score_REF`, the CFD risk score, `PAM_creation`, and `CFD_score`, which is the higher of the
  REF and ALT scores. Each indel row now starts at its first aligned base and shows as REF the
  reference bases its target covers from there, gapped as its target. Its cluster position, which
  the merge of a cluster's rows sorts and groups on, moves with its start: an RNA-bulge indel row on
  the + strand no longer comes first among rows that tie exactly, and, as for SNP rows, the merge
  lists once the alignments of a site that name the same variants with the same carriers (the best
  of them: the next entry). Measured
  on the search above, rerun genome-wide with this fix alone: before it, 238 of the 5,047 indel rows
  of the highest-CFD block started one base early and 4,467 showed a REF sequence that is not the
  reference at their start; now each of the 5,045 shows the reference at its start. On those rows
  `CFD_score_REF` changed on 785 (`PAM_creation` no longer reads this REF: the entry "An indel
  row was flagged as creating a PAM the reference already has"), and `CFD_score` went down on 218
  and up on 16 (chrX:42118270, 0.149 -> 0.017: the old value was the misaligned REF's, so the row
  left the report's CFD >= 0.05 table, as did 5 others). Four clusters now report the row of SNPs
  that has the same sequence, CFD and carriers as their indel row, and two indel off-targets
  that sat in a reference off-target's cluster because of their early start are rows of their own
  (chr3:55057499, CFD 0.087, 20 cis carriers; chr16:12067029, CFD 0.069, 1). The alternative
  alignments went from 722,564 to 722,347 rows, and 39 rows of the integrated results changed only
  their `Other_motifs` count. The report's tiers keep their sites, some one base later, except for
  those CFD >= 0.05 rows, the CFD >= 0.05 table gaining the two new rows and chr2:33157279 (whose
  REF now scores 0.1), and one tie at the top-1000 table's cut-off (CFD 0.188), now broken the other
  way. The SNP+indel companion keeps its 1,618 lines, one per alignment, the off-target start one
  base later on those rows; counted once each, as in the first entry and in the report, it went
  from 336 to 339 lines, all CONFIRMED, as some of those rows no longer share their line with
  another alignment of their site. The same search of the README's example guide,
  `CTAACAGTTGCTTTTATCAC` (the README search), keeps its 1,672 lines, 351 counted once each
  before and 363 now.
  Apart from `Other_motifs` counts and those four rows of SNPs, no reference or SNP-only row
  changes, nor do the perfect matches and the banner. The search takes as long as before, with the
  same peak memory. **Affected:** every search that allows RNA bulges (`--bRNA` 1 or more; the
  recommended default allows one) with a variant dataset that has indels, in every release, with or
  without the overlay and with `CRISPRME_INDEL_SNP=0` too; with a 5' PAM, every indel row with an
  RNA bulge. **What to do:** run such searches again. Covered by
  `PostProcess/test_indel_row_coordinates.py` (one and two RNA bulges, both bulge types, a DNA bulge
  and none, on both strands, with an NRG and a TTTV PAM, with `CRISPRME_INDEL_SNP=0` too) and the
  SNP+indel oracle, which now checks every indel row's REF sequence against the reference at its
  start.
- **Of the alignments of one site that name the same variants with the same carriers, the merge
  reported the first it read, not the best.** The merge of a cluster's rows lists such alignments of
  an indel row once and drops the others from both tables. It kept the first of them in the order
  its input is sorted, where alignments tied on score and on mismatches + bulges come in text order
  (an `RNA` alignment before an `RNA,DNA` one), so with the default `--sorting-criteria`
  (mismatches + bulges, then mismatches) the alignment reported could have one mismatch more and one
  bulge fewer than a dropped one, and in the fewest mismatches + bulges block another CFD. It now
  keeps the best of them by the order that picks each block's representative; among alignments
  that tie exactly there, the one that order's last tie-break puts first (the aligned sequence first
  in text order), whatever order they came in. Measured on the search above, this fix against the
  code before it: of its 182,367 integrated rows, 243 show another alignment of the same site,
  variants and carriers. In the highest-CFD block that is 56 rows, 12 with one mismatch fewer and
  one bulge more at the same CFD and 44 an alignment of equal rank; in the fewest mismatches +
  bulges block 232, 94 with one mismatch fewer and one bulge more (47 at another CFD) and 138 of
  equal rank (88 at another CFD, as that block's order does not look at CFD), and in 4 clusters the
  better indel alignment now comes before the cluster's SNP row, which moves unchanged to the
  alternative alignments; in the CRISPR-Bulge block 135 of equal rank. The alternative alignments
  keep their 722,347 rows, 191 of them changed in the same ways. Against the run before the
  previous entry's fix, no reported alignment has more mismatches: the 4 rows of the highest-CFD
  block and 18 of the fewest block that fix had moved to the worse alignment show the one reported
  before it again. The README search changes 323 of its 170,657 integrated rows the same way (of
  the 3 + 15 rows that fix had made worse, 16 show the alignment of before and 2 one of equal rank
  to it), and the search above at population level 241 of 211,830 (with no alternative alignments
  there, the 5 SNP rows that give the fewest block to a better indel alignment leave it). The
  report's tables keep their sites (one row of the <= 4 mismatches + bulges table now starts
  elsewhere); no carrier, rsID, AF, row count, reference or SNP-only row changes, the SNP+indel
  companion is the same, and the summaries and the raw observed-haplotypes sidecar follow the
  tables. **Affected:** every search with a variant dataset that has indels, in every release, with
  or without the overlay and with `CRISPRME_INDEL_SNP=0` too (until the previous entry's fix a +
  strand indel row with RNA bulges had a cluster position of its own and did not meet the site's
  other alignments). **What to do:** run such searches again.
  Covered by `PostProcess/test_representative_tiebreak.py`.

- **`--personal_annotation` reads a bgzip- or gzip-compressed BED, as its `--help` asked.** The
  help said the file "must be compressed using bgzip", but since 2.2.0 the personal BED has been
  read as plain text, so a bgzipped one reached the sort garbled and every search given one
  stopped before it began, with or without `--annotation` (`No tabs/spaces found at line 1 ...
  Error: Sorting BED file failed`, exit 1; the message never named compression). A compressed
  file, told by its content and not its name, is now decompressed first, and a damaged one stops
  the search with one line that says so. `--help` and `docs/INPUT_FORMATS.md` now say that a
  plain, bgzipped or gzipped file works. Measured through the real CLI on a toy genome: a
  bgzipped or gzipped personal BED, alone or with a plain or bgzipped `--annotation`, now gives
  the plain BED's results byte for byte, where it stopped at exit 1; with a plain BED the results
  are unchanged, byte for byte. Covered by `PostProcess/test_annotation_tmpdirs.py`.
- **`complete-search --help` and the docs said a search without the CRISPR-Bulge scorer env
  completes on CFD only.** Since 2.7.3 `complete-search` refuses to start while the `cbulge` env
  or its weights are missing or broken, naming the fix (`crisprme.py scorer-env create`;
  `crisprme.py scorer-env doctor` says what is wrong), and runs CFD-only, with the CRISPR-Bulge
  columns at `-1`, only under `CRISPRME_SKIP_SCORER_ENV=1`, as README §1.1.2 says. The
  `--compute-backend` help, its README entry, the README's scorer paragraph,
  `docs/TROUBLESHOOTING.md` (which added "rather than failing") and METHODS now say so, and that
  `targets-scoring` and a search started from the web interface do not check first: with the env
  absent they complete CFD-only, with the CRISPR-Bulge column at `-1` and a banner in the log.
  Nothing else changes. Covered by `PostProcess/test_complete_search_flags.py` (the help) and
  `PostProcess/test_annotation_tmpdirs.py` (the refusal).
- **The installers and the docs give the measured image and install sizes.** The one-line
  installers said the engine image is ~800 MB: `docker pull pinellolab/crisprme:latest`
  downloads 4.84 GB on amd64 (Windows, Intel Macs, most Linux hosts) and 1.81 GB on Apple
  Silicon, summed from the registry manifests, and unpacks to ~7 GB or more. They now say a
  ~5 GB download, ~1.8 GB on Apple Silicon. They also asked for a data folder with ~45 GB free,
  which is the download; the README, the website, `docs/DATA_LAYOUT.md` and the Quickstart said
  ~85 GB on disk and ~100 GB free, and `docs/TROUBLESHOOTING.md` ~3 + 40 + 50 GB. A default
  variant-aware install (`download --what all`, then
  `download --what index --index-name NRG_3_hg38+hg38_HGDP1kGP`) measures 97.9 GB, and peaks
  around 103 GB while the genotype store unpacks beside its archive, so ~100 GB free was full
  before the first result. Every one of them now says ~98 GB on disk and ~150 GB free, the
  Quickstart's breakdown lists the indel genotype store and the indel logs (14 GB it left out),
  and `install/README.md` names the figures to keep in sync. Covered by
  `PostProcess/test_documented_sizes.py`, a new step of `unit-tests.yml`.
- **The `lucapinello/crisprme-data` card said every index there works with older clients.** Its
  overview said so, while the same card, `docs/INDEX_PROVENANCE.md` and this changelog say a
  2.8.0 search of the rebuilt `NNN_3` archives fails or reports malformed rows. It now says any
  release can read them and to use the rebuilt `NNN_3` archives with 2.8.1 or later. The live
  card is corrected when the release uploads `docs/hf/crisprme-data_README.md`.
- **`docs/DYNAMIC_PAM_INDEX_COMPAT.md` read as a description of 2.8.1.** The page, new in 2.8.1,
  is the design written before `--prune-pam` was built, and described what does not ship: a
  `complete-search` that adds `--prune-pam` itself when the PAM is narrower than the index, a web
  PAM picker, an `index_meta.json` sidecar on every PAM-less index, and a `pinellolab` repository
  for PAM-less indexes. A status note under its title now says what 2.8.1 does: the flag is
  explicit, needs `--index-path` and is command-line only, and only `complete-test` passes it
  itself, to search a 3′ all-N index wider than 3 nt such as the K = 8 one; an index serves only
  its own PAM or, all-N, a narrower one; no `index_meta.json` is written or read (the PAM file
  is recorded in a `.pam_build` by `build-index-only` and by a search that builds an index);
  `NNN_3` is in `lucapinello/crisprme-data` and the 8-nt-flank indexes in
  `lucapinello/crisprme-data-general-index`. The sections that describe the rest are marked
  planned, and its example of the engine's subset rule no longer has `NRG` serve `NGA`.

- **History lists the jobs newest first again.** It sorted them by start time but read each row by
  the place the job had in the `Results/` folder listing, so the table showed them in that order,
  with the newest job anywhere in it. Each link opened the job named in its row. Since an upstream
  change of 2025 (2.8.0 too). Covered by `PostProcess/test_history_page_assembly.py`.
- **The caption under the results-page matrix said what VARIANT counts wrongly.** It said VARIANT
  counts the sites that exist only because a variant creates them (`Not_found_in_REF`), and
  REFERENCE the sites in the reference genome, even where a variant alters them. The matrix counts
  as VARIANT every site whose alignment reported for the selected filter criterion is a variant one
  (`REF/ALT_origin` alt): one a variant creates, and one a variant changes, for example to fewer
  mismatches. The shareable report's matrix is the one that counts only the first, so its VARIANT
  total can be smaller: on the walkthrough's per-sample search the page shows REFERENCE 12 /
  VARIANT 6 (3 of the 4 perfect matches under VARIANT) and the report 17 / 1; on a genome-wide
  HGDP + 1000 Genomes search (4 mismatches, 1 DNA and 1 RNA bulge), 105,217 / 84,732 against
  116,092 / 73,857. The caption now says so. The counts, the Download General Table file and the
  report are unchanged. Since 2.4.0. Covered by `PostProcess/test_web_results_links.py`.
- **The shareable report's Search mode row named how the mode was chosen, and was often wrong.** It
  read `Population-level (default)` in every population-level report and
  `Per-sample (--per-sample)` in every per-sample one. Per-sample is the default on a genotyped +
  phased index (such as the default HGDP + 1000 Genomes one), where population-level is the
  `--population-level` opt-out, and a web search passes no flag. A search records only the mode
  that ran, so the row now names that mode, `Population-level` or `Per-sample`, followed by the
  same text as before. The same labels in 2.8.0. Search results are unchanged; to correct a report
  built earlier, rebuild it with `crisprme.py generate-report --result-dir Results/<job>`. Covered
  by `PostProcess/test_generate_report.py`.

- **An indel row was flagged as creating a PAM the reference already has.** The reference bases the
  `PAM_creation` test read for an indel row were its REF alignment's, read from the row's start; on
  the + strand with a 3' PAM (on the - strand with a 5' one, such as Cas12a's) a deletion or an
  insertion in the protospacer moves the PAM `len(REF) - len(ALT)` bases from there, so the test
  read other bases, and a PAM the reference already has was flagged as created: on the WALK panel
  the rows chr2:10000 (`rsW_J_del`) and chr3:20000 (`rsW_N_del` + `rsW_N14`) showed `PAM_creation`
  TGG over a reference TGG, counted in the web's Summary by Mismatches/Bulges and Summary by Sample
  (S2, S4, S6) and on the Personal Risk Card (S4 "PAM creation 2"). The test now reads the reference
  bases the PAM sits on, through the indel; a PAM that holds an ALT base or spans a deletion's
  junction keeps the REF alignment's bases, as before, and so does a PAM on the other side, which no
  indel inside the target moves. **Affected:** indel rows of every variant search since
  `PAM_creation` was first set on them (2.7.10, #94), in 2.8.0 too; only that column and the counts
  built from it change (the report's `PAM_creation`, the summaries, the Personal Risk Card, the
  web), not the detection, scores, carriers or ranking. Measured genome-wide on the default HGDP +
  1000 Genomes index (per sample, 4 mismatches + 1 DNA + 1 RNA bulge), on the highest-CFD block: for
  guide `ACTGAAATCTGTAAGCAGGC` (NRG) the flag is no longer set on 1,954 indel rows and is set on 1
  more; rebuilt from the reference through each row's variants, every one of the 1,834 of them that
  could be checked lies over a reference PAM and the one more over none; of the rows still
  flagged that could be checked, 11 hold a PAM the reference lacks and 120 a PAM that holds a
  base of the indel, flagged as before, and the other 55 (186 in all) have their PAM across the
  indel's junction or inside a long insertion, also flagged as before. For the README's guide, `CTAACAGTTGCTTTTATCAC`, 2,655 no longer set (2,561
  checked, all over a reference PAM; of the rows left that could be checked, 19 + 150), which on its report changes that column, and no
  other, on 15 rows of the top-1000 table and 2 of the recommended panel; for TRAC,
  `CTCTCAGCTGGTACACGGCA`, 1,124 no longer set and 1 more (1,047 checked; of the rows left that could be checked, 10 + 89); for
  `ACTGAAATCTGTAAGCAGGC` on the NRR index, 2,761 and 2 more (2,585 checked; of the rows left that could be checked, 15 + 196). **What
  to do:** run such searches again. Covered by `PostProcess/test_indel_pam_creation.py` (the WALK J
  and N rows among them) and `PostProcess/test_indel_row_coordinates.py`.

- **A web search refused for an index a newer CRISPRitz built now says why on its status and
  results pages.** The search stops, as it should, with one ERROR (`<index> was built by a newer
  CRISPRitz (... is in index format 2, ...): this CRISPRme reads index format 1 only ...`, and what
  to do), but the job status page and its results link (`/load` and `/result`) knew only the other
  refusals' ERRORs, and said "The selected result encountered some errors, please remove it and try
  to submit again.": submitted again, the search was refused the same way, and the reason was shown
  only under Show full log. They now say "The search was not run: " and the ERROR, as they do for
  the other refusals. The search form gives no warning of such an index before Submit: which index
  a search reads is decided by the search script, and the form would need its own copy of that
  choice; after Submit, those pages say why. New in 2.8.1. Covered by
  `PostProcess/test_results_summary_and_status.py` and `PostProcess/test_web_results_links.py`.
- **The search form says before Submit that a variant dataset has no sample list, and how to get
  one, whether its variant index was built in Settings or downloaded.** Removing a VCF dataset in
  Settings takes the sample list the page wrote for it (`samplesIDs/<dataset>.samplesID.txt`) and
  leaves its variant index, and the search form still offers the dataset if its name begins with
  its genome's and an underscore (as `hg38_<name>`; one named otherwise is not offered until it is
  added again). The note under the bulge options then offered its search, and
  Submit refused it, saying to download its index again, which installs the list, or to add the
  file yourself: an index built in Settings cannot be downloaded, and one downloaded is not
  downloaded again while it is installed (Settings answers "already installed — nothing to
  download", and `crisprme.py download --what index` skips a complete install whatever its list).
  The note offered the search of any dataset Submit refuses for want of its list (one whose VCFs
  name samples but which has no list yet, too). It now says what Submit says, as it does of a
  sites-only dataset or of one added as a single multi-chromosome VCF file, and for a dataset
  whose VCF folder is not there the message says, if its index came from HuggingFace, to remove
  the index in Settings and download it again there, which installs the list; to add the VCF
  dataset again in Settings under its name, which writes the list; or to add the file yourself. A
  merged panel, whose list Submit makes from those of its datasets, is offered as before. New in
  2.8.1. Covered by `PostProcess/test_web_bulge_notes.py`.
- **Submit with a genome or PAM selected that is not installed says what is missing and where to
  add it, instead of failing.** On a fresh data folder, which holds no genome or PAM until some
  are added in Settings / Data Manager, Load Example selects `hg38` and `20bp-NRG-SpCas9`, and
  Submit's input check opened `PAMs/20bp-NRG-SpCas9.txt` (the default one, too, with no PAM
  selected), which is not there: the check failed with a server error (HTTP 500), no "Missing or
  wrong input" dialog opened, and the page did nothing. It read the genome folder of a genomic
  sequence given by BED coordinates the same way, so a genome not installed failed too, and so did
  coordinates on a sequence whose FASTA the genome folder does not hold, or past the sequence's
  end. The dialog now lists the genome and the PAM that are not installed, with where to add one
  in Settings (Add a reference genome, Define a nuclease / PAM), and the BED coordinates it cannot
  read; the bulge check, which needs both, waits for them. Pre-existing: 2.8.0 did the same.
  Covered by `PostProcess/test_web_bulge_notes.py`.
- **The web interface no longer prints a `BiopythonWarning` as it starts on a Bioconda install.**
  A stray `site-packages/pyproject.toml`, which conda-forge's `dash-bootstrap-components` ships,
  makes Biopython warn at import that it is imported from inside its source tree. `crisprme.py`
  has filtered that warning since 2.7.10, but `web-interface` starts `index.py` in a new
  interpreter, which inherits no filter and whose pages import Biopython. `index.py` now sets the
  same filter before its first import. The Docker image and `install_from_source.sh` remove the
  stray file, so they never showed it. Pre-existing. Covered by `PostProcess/test_app_settings.py`:
  a check of `index.py`'s code, which runs everywhere, and its imports run as `web-interface` runs
  them, with Biopython beside a stray `pyproject.toml`, which runs where the web stack and
  Biopython are installed: in the image, where `web-e2e.yml` runs it with the other tests that
  skip in the light job.

- **A failed `complete-search` ends on its summary of the failure, with exit status 1 and no
  Python traceback.** It printed where and why the run failed (`CRISPRme run failed.`, the stage,
  the last lines of `log_error.txt`, the log's path), then raised an `OSError`, so every failed
  search, the refusal of an index a newer CRISPRitz built among them, went on with `Traceback (most
  recent call last): ...` and an `OSError` line that only repeated the log's path.
  `assembly-search` added a traceback of its own when a haplotype's search failed; it now ends in
  one line, `Error: Haplotype search failed for --output <name>! See <log> for details`, which the
  web's assembly job reads as the job's failure, as it read the traceback. Exit statuses are
  unchanged, and a failed search still removes its annotation temp folders. Pre-existing, in 2.8.0
  too. Covered by `PostProcess/test_build_index_only_atomic.py`,
  `PostProcess/test_annotation_tmpdirs.py` and `PostProcess/test_assembly_haplotype_genomes.py`.
- **The documented self-test no longer reports a HuggingFace failure for files the data repo does
  not host.** `CRISPRME_ALLOW_ONDEMAND_BUILD=1 crisprme.py complete-test --chrom chr22
  --vcf_dataset 1000G` always printed `HuggingFace fetch failed for
  ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz (404 Client Error ...
  Entry Not Found for url ...); falling back to original source`, then downloaded the VCF from EBI
  and passed. `complete-test` tries the Hugging Face data repo first for the chromosome's FASTA,
  the VCFs and the sample lists it downloads (the annotations come from GitHub), and
  `lucapinello/crisprme-data` holds no raw 1000 Genomes or HGDP VCF (its `vcfs/` holds the
  source VCFs of the three shipped panels), nor `samplesIDs.HGDP.txt`, nor the unpacked FASTA of
  any chromosome but chr22, so `--vcf_dataset HGDP` and `--chrom chr21` printed it too. A file the
  Hub answers it does not hold is now said in one line on stdout, `<file> is not on HuggingFace
  (lucapinello/crisprme-data); downloading it from its original source` (`from UCSC` for a
  FASTA). Any other failure to fetch a file, such as no connection or a checksum that does not
  match, is still a warning on stderr, word for word as before. What is downloaded, and from
  where, is unchanged. Pre-existing, in 2.8.0 too. Covered by `PostProcess/test_complete_test.py`.
- **`setup` no longer reports a HuggingFace failure for files the data repo does not host
  either.** `crisprme.py setup`, which downloads the legacy database of the CRISPRme web server,
  tries the Hugging Face data repo first for the chromosome's FASTA, the 1000 Genomes and HGDP
  VCFs and the two sample lists, and printed `HuggingFace fetch failed for <file> (404 Client
  Error ... Entry Not Found for url ...); falling back to original source` (`to UCSC` for a FASTA)
  on stderr for each one the repo does not hold: every VCF, `samplesIDs.HGDP.txt` and the
  unpacked FASTA of any chromosome but chr22, so `setup --chrom chr22` printed it three times,
  and a whole-genome `setup` 47 times. It now says each in one line on stdout, as
  `complete-test` does: `<file> is not on HuggingFace (lucapinello/crisprme-data); downloading it
  from its original source` (`from UCSC` for a FASTA). Any other failure to fetch a file is still
  a warning on stderr, word for word as before. What is downloaded, and from where, is unchanged.
  The setup guide, `docs/crisprme_data_setup_051826.md`, said `setup` pulls the genome and the
  variants from their original sources, a single chromosome's FASTA from UCSC, and the website and
  `setup --help` that it downloads everything from them; all three now say `setup` takes two files
  from the data repo, `chr22.fa` for `--chrom chr22` and `samplesIDs.1000G.txt`, and everything
  else from UCSC, EBI, Sanger or GitHub. Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_setup_legacy_database.py`, a new step of `unit-tests.yml`.
- **The `lucapinello/crisprme-data` card says what its `genomes/hg38/` holds, and lists its
  `guides/`.** Its layout, kept from the live card, gave the folder as a per-chromosome FASTA
  mirror, `chr1.fa … chrX.fa`. The repo holds one gzipped FASTA per hg38 sequence (`chr1.fa.gz` …
  `chrY.fa.gz`, `chrM.fa.gz` and the alt, random and unplaced contigs: 455 files, which
  `download --what genome` unpacks) and one unpacked FASTA, `chr22.fa`, which `complete-test` and
  `setup` fetch as is. The layout also left out the repo's `guides/` folder, which holds
  `sg1617.txt`, the example guide `CTAACAGTTGCTTTTATCACNNN` (no `download` fetches it), and the
  card itself, `README.md`. The layout now lists all of these, as the repo's file list gave them on
  2026-11-04. The live card is corrected when the release uploads
  `docs/hf/crisprme-data_README.md`.
- **`complete-test` run again over an earlier run's results names every folder in its way, and
  exits 2.** It named only the first such folder in sorted order, so after a benchmark-mode run it
  named `Results/crisprme-test-out_cas12a_hbg`, one of six, and a user who deleted it was stopped
  five more times; it stopped the prebuilt-index smoke on those six folders too, though the smoke
  writes only `crisprme-test-out`; and it exited 0, which a script or a CI step reads as a pass
  though nothing ran. It now names, in one line, every folder there of the run's own mode (the
  benchmark mode's `crisprme-test-out_<benchmark>`, the smoke's `crisprme-test-out`) and exits
  with status 2 before it downloads or searches anything; `crisprme.py` passes the 2 on, as for a
  refused `--chrom`. A folder of the other mode no longer stops a run, and the `CRISPRme complete
  test encountered an error` line of a failed run names only its own mode's error logs. README
  §2.2.2 says how to run a mode again. Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_complete_test.py`.
- **A search's `log_verbose.txt` keeps every `Searching for INDELs in` and `Search ended for
  INDELs in` line.** `pool_search_indels.py` printed them from its pool's workers without flushing
  them, and leaving the pool terminates each worker it finds idle, with the lines it had not yet
  written: a search's log missed 3 to 23 of them, a different number each run.
  `pool_index_indels.py`, which builds a missing INDELS index for a search and for
  `build-index-only`, lost its `Indexing INDELs in` lines the same way. Both flush them now; no
  result changes. Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_indel_empty_chromosome.py`.
- **A source install gets the web stack the Docker image and the Bioconda package run.**
  `environment.yml`, which `install_from_source.sh` installs into and which says it mirrors the
  Dockerfile's validated dependency set, left `flask`, `flask-caching`, `flask-compress` and
  `werkzeug` unpinned, and `cachelib` out. The Dockerfile and the Bioconda recipe pin them (`flask`
  3.1.3, `flask-caching` 2.4.1, `flask-compress` 1.24, `werkzeug` 3.1.8, `cachelib` 0.17.0), as
  an unpinned `flask-caching` once drifted to a release that crashed the web app at import; solved
  for linux-64 on 2026-11-03, the file took `flask-caching` 2.5.1, `flask-compress` 1.26 and
  `werkzeug` 3.1.9. It now pins the five as the Dockerfile does, and a dry-run solve of it for
  linux-64 gives the very builds of the release image. An environment created from the earlier
  file keeps the versions it got: create it again to get these. Pre-existing, in 2.8.0 too.
  Covered by `PostProcess/test_install_from_source.py`.

- **The `--help` of `complete-search` and `assembly-search` no longer says an annotation BED must be
  bgzip-compressed.** `--annotation` and `--gene_annotation` read a plain BED as well (both go
  through `_sort_annotation`, which has always taken either); the help said bgzip was
  required. `docs/DYNAMIC_PAM_INDEX_COMPAT.md` also no longer says that CRISPRme 2.8.0 can search
  the published `NNN_3` with no update: it could search the first archive (2026-10-25), and a 2.8.0
  search of the rebuilt one can fail or report malformed rows (see the `NNN_3` entry above).
  Text only.

- **Settings answers a personal-assembly bundle it refuses with the reason, as a refusal (HTTP
  400).** The upload took each refusal of a bundle for a failure of the server: a `metadata.json`
  naming a path outside the bundle and a FASTA file named with what a shell reads (both refused
  since 2.8.1), and an archive packed otherwise, with more than one top folder, holding a link or
  a device, or named after an assembly already installed, were answered HTTP 500 with
  `finalize failed: ...`, which the browser logs as a failed request, while the upload answers its
  other refusals 400 with the reason. The import now raises its own error for a bundle it refuses
  (`personal_assembly.BundleError`, a `ValueError`), which the upload answers 400 with the reason
  alone, shown on the page as before; any other failure is still answered 500. Pre-existing, since
  2.6.0. Covered by `PostProcess/test_settings_progress.py`.
- **`complete-search` refuses a PAM file it cannot read, and `--index-path` or
  `--vcf-filter-pass-values` with no value, in one line, before it does anything.** A PAM file
  named against the `<length>-<motif>-<CasName>.txt` convention (the nuclease's name is read from
  it), one holding two motif lines or a first line that is not `<motif> <length>`, and
  `--index-path` or `--vcf-filter-pass-values` given no value ended the search in a Python
  traceback (a `ValueError` nothing caught), once `Results/<output>` was made, which stayed,
  empty, and once the annotation was sorted (about 30 s with the shipped one). Each is now one
  `Error: ...` line and exit 1, as the other input errors are, checked before the annotation is
  read or any folder is made; an `--index-path` that names no folder, refused in one line before,
  no longer leaves the output folder either. `docs/INPUT_FORMATS.md`, which said that a misnamed
  PAM file fails with an `IndexError` and that a second line is silently ignored, says so.
  Pre-existing, since 2.2.0. Covered by `PostProcess/test_complete_search_flags.py`.
- **`complete-test` with nothing to search exits 2.** Its prebuilt-index smoke, which it runs
  without `CRISPRME_ALLOW_ONDEMAND_BUILD` (as in Docker when the variable is written in front of
  `docker run`, on the host), said how to download what was missing in a folder with no prebuilt
  index, or with one whose genome is not there, and exited 0, which a script or a CI step reads
  as a pass though nothing ran. It now exits with status 2, as when an earlier run's results are
  in its way, having said the same, and `crisprme.py` passes the 2 on. README §1.2.2 and §2.2.2
  and `docs/DOCKER_QUICKSTART.md` say so. Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_complete_test.py`.
- **The report says what its ZIP and the result folder hold.** The default (slim) report said the
  full list of variant-contributed sites "is written to `variant_created.tsv` in the result
  directory (re-run with `--report-full` to bundle it into the archive)", but no run writes that
  file: the tier goes into the ZIP only, and only under `--report-full`. Its Downloads note said
  the bundled per-threshold subsets included the variant-created one, the methods note of its
  panel that the complete raw integrated results were among the bundled downloads, and the legend
  that the variants of a dense window were in the bundled `high_variant_density_regions.bed`: the
  slim ZIP holds none of these, and the full one bundles the windows near the top-ranked sites, as
  `high_variant_density_regions.bed.gz`. Each sentence now says what the slim ZIP holds, where the
  rest is in the result folder (the variant-created sites are the integrated results' rows whose
  `Not_found_in_REF` is `y`, a window's variants are in its `*high_variant_density_regions.bed`
  files) and what `--report-full` adds; the full report names what it bundles; a search with no
  variant-created site says it has none, and a wider CFD ≥ 0.05 net of no site is not called a
  bundled download. On a slim and a full report of a population-level and of a per-sample search,
  only these sentences change, and every other file of the ZIP is the same.
  `generate-report --help`, which said `integrated_results.tsv.gz` is bundled by default, and
  README §2.2.9 say what the slim ZIP holds too, and the website's example report
  (`docs/example-report.html`, a slim 2.8.0 report, which said all four) gets the four sentences
  as 2.8.1 renders them there, and nothing else. Pre-existing, since 2.7.10. Covered by
  `PostProcess/test_generate_report.py`.
- **A home that cannot be written in no longer makes every command print matplotlib's and
  fontconfig's complaints.** With a home CRISPRme cannot write in (`apptainer run --no-home`, or
  `--home` on a read-only folder; `docker run --read-only`), each command printed on stderr that
  matplotlib had made a temporary folder (`... is not a writable directory`,
  `Matplotlib created a temporary cache directory ...`), as `crisprme.py` imports it when it
  starts, and `Fontconfig error: No writable cache directories`, from the `fc-list` that
  matplotlib's font-cache build runs: 815 bytes with the release SIF on an HPC node with a
  read-only home, 635 with no home, from `complete-search` and `generate-report` alike. A search's
  steps write their stderr to its error log, and a step whose log is not empty fails, but they
  printed nothing: matplotlib had passed its folder on to them (`MPLCONFIGDIR`), so a per-sample
  and a population-level variant search of the synthetic genotyped dataset of the SNP+indel oracle
  ran to the end there, their error logs empty (`docker run --read-only` makes `/tmp` read-only
  too, and needs `--tmpfs /tmp` or `CRISPRME_TMPDIR`, as `docs/TROUBLESHOOTING.md` §1 now says).
  `crisprme.py` now gives matplotlib a temporary folder of its own before any command runs (in
  `CRISPRME_TMPDIR` when set, which it now applies before its imports too), removed when the command
  exits (one killed by a signal leaves it); when the home's `~/.cache` cannot be written, that
  folder is `XDG_CACHE_HOME` too, for fontconfig's cache and those of the other programs a command
  runs, but `HF_HOME` stays `~/.cache/huggingface`, where `hf auth login` saves a login, so
  `publish-index` still takes a login saved there and a download on a conda or source install still
  sends it. With a writable home, or `MPLCONFIGDIR` set, nothing changes. Run the same way with this
  change, the same searches and `generate-report` print nothing, with either home, and the searches'
  error logs stay empty. `docs/TROUBLESHOOTING.md` §1 (what goes to the temporary folder, and what
  stays) and the README's Apptainer note say so. Pre-existing, in 2.8.0 too. Covered by
  `PostProcess/test_configure_tmpdir.py`.

- **The report no longer says that a MAF of 1e-05 is a display floor.** The MAF note under the
  top-1000 tables and the legend's MAF entry said that a variant whose source allele frequency is
  0 is shown at a display floor of 1e-05 so that it renders on the log-scale plots, to be read as
  "present, frequency effectively 0"; the README's MAF column and METHODS sections 7 and 8 said
  so too. No release with these texts applied it: up to 2.3.3 `resultIntegrator.py` wrote 1e-05
  for an allele frequency of 0, and since 2.4.0, the first release with them, it writes `NA` for
  one that is 0 or missing, which the report leaves out of a row's MAF, the lowest frequency of
  the row's variants, blank when none of them has one; a frequency below 1e-05 is shown as it is,
  and the plots' log scale is their rank axis, a frequency only sizing a point. The note and the
  legend now say so, in that one sentence of each, in every report (the combined report of
  `assembly-search` too), as do the README, METHODS sections 7 and 8 and the website's example
  report (`docs/example-report.html`, a 2.8.0 report, which gets the sentence as 2.8.1 renders it
  there and nothing else). The rest of each report is unchanged, byte for byte, and no result
  changes. Covered by `PostProcess/test_generate_report.py`.
- **The report's MAF note no longer says that an indel's MAF is blank.** The note under the top-1000
  tables gave an indel-derived variant as one whose MAF is blank, the frequency registry being
  SNP-only. The registry is, but the indel post-analysis gives an indel the `AF` of the index's
  indel log, which CRISPRitz `add-variants` copied from the VCF's `INFO/AF`, in either mode and
  with or without the dict-less tiers, and the report shows it as it shows a SNP's frequency. In
  the self-test panel's `--per-sample` report with the tiers (the README's guide, `20bp-NGG-SpCas9`
  PAM, 4 mismatches, 1 DNA and 1 RNA bulge), the indel off-target at chr22:33985503 shows 3.00e-02
  and the indel-and-SNP one at chr22:21052642 1.80e-01, and the 3 of its 184 variant rows whose MAF
  is blank are indels whose `AF` reads 0 in the indel log (the VCF rounds it to two decimals); the
  183 indel rows of the website's example report all show one. The note now says that an indel has
  the `AF` of the index's indel log, and that its MAF is blank where the log gives that `AF` as 0,
  or not at all, in every report (the combined report of `assembly-search` too). The log gives
  none for a record that has `AF` at another place in `INFO` than the VCF's first record (the known
  limit on the place of `AF` under Changed), nor for any indel of the mega index, whose VCF has no
  `INFO/AF`. The README's MAF column, METHODS sections 3 and 7 and the example report
  (`docs/example-report.html`, which gets the note as 2.8.1 renders it there) say so too. Nothing
  else in a report changes, and no result changes. Pre-existing: the note has said so since 2.4.0,
  which wrote it. Covered by `PostProcess/test_generate_report.py`.
- **The report of a `--per-sample` search on an index without the dict-less tiers says what the
  search reported.** On such an index (one built without `--samplesID`, such as the one the
  benchmark `complete-test` builds), the report's Search mode row now says what
  `complete-search`'s banner says: the carrier samples are named, with the `AF` of the classic
  per-sample dictionaries (an indel's, of the index's indel log), which `add-variants` copied from
  the VCF, and no CONFIRMED/PUTATIVE cis phasing, SNP+SNP co-occurrence or exact joint allele
  frequency is reported, as they come from the tiers; a dense window can still be reported by its
  greedy worst-case alignment (the known limit on an index without the dict-less tiers, under
  Changed); and to get the tiers, rebuild the
  index with `build-index-only --samplesID` or download a prebuilt one. The texts that made the same
  claims elsewhere in the report now say what holds for those datasets: the Allele-frequency basis
  row and the MAF note under the top-1000 tables (a SNP's frequency is the `AF` of those
  dictionaries, not AC/AN, and one whose `AF` they give as 0, or not at all, has no frequency and is
  blank), the legend's MAF entry (no joint allele frequency is computed, and a variant whose `AF`
  the dictionaries or the indel log give as 0, or not at all, is left out of a row's minimum), the
  legend's Observed entry and the caption of the top-1000 tables (a dense window's greedy alignment
  lists the carriers of any of its variants, not its exact cis carriers). When no dataset of the
  search has the tiers, the Observed cell of such an alignment (a row of two or more SNPs flagged in
  `High_complexity_region`), in the report's tables and in every curated TSV that holds it, reads
  `N carriers (>=1 of K vars, poss. chimera)`, as in a population-level search, and links its site's
  other greedy alignments as "N other variant combinations". No column says which dataset a row
  comes from, and two datasets can name the same samples, so in a search that also has a dataset
  with the tiers, whose dense windows come as observed haplotypes flagged there too, every row keeps
  its cell, and the legend and the caption say why. The report read `.search_mode` alone, so every
  per-sample report said "Every per-sample haplotype is reported with CONFIRMED cis phasing, named
  carrier samples and exact joint allele frequency", AC/AN over the genotyped panel, an exact joint
  allele frequency and exact cis carriers. The self-test panel's search (the NGG index the README's
  self-test builds, `NGG_2_hg38_chr22+hg38_1000G`; the README's guide with the `20bp-NGG-SpCas9`
  PAM, 4 mismatches, 1 DNA and 1 RNA bulge) has no CONFIRMED line in any of its files; `Variant_MAF`
  is NA on 154 of its 189 alt rows (3 of 184 with the tiers), those whose variants' AF reads 0 in
  the VCF, which gives it to two decimals; four two-variant rows show the frequency of their
  commoner variant (0.09 to 0.86: chr22:16858220 shows 8.10e-01, from `Variant_MAF` "NA,0.81") for a
  haplotype that one to five individuals carry (9.81e-04 and 1.96e-04 with the tiers); and the 5
  greedy rows read "16, 40, 22, 18 and 18 cis carriers", three of them with a link to "N other
  observed haplotypes", though none of the 102 individuals they list (114 times) carries every
  variant of a row that lists it. The report cannot tell from the results, nor from the install,
  whose index can have the tiers by the time the report is built again, so `complete-search` now
  records the datasets its banner names in the result folder (`.untiered_datasets`), beside every
  dataset it searches (`.variant_datasets`), as it records `.search_mode`; a report built again from
  an earlier search's folder keeps the old texts. With the tiers this change leaves the report as it
  was, byte for byte (but for the order of tied rows, which the last entry below changes in every
  report), and no result changes. The `--per-sample` texts of `complete-search`'s help and of the
  README, the README's MAF column and METHODS sections 3 and 7 now say so too. The
  observed-haplotypes callout of Section 5 and the header of `observed_haplotypes.tsv`, as in every
  mode, and the download button of a greedy row's modal, which names the whole file, still call its
  rows observed haplotypes. The web search form offers per-sample only on an index with a genotype
  store, so a web search is never such a search. Pre-existing: the row has read so since 2.5.3,
  the allele-frequency texts since 2.4.0, the legend's entries since 2.6.0, the caption since
  2.7.10 and the Observed cell since 2.8.0. Covered by `PostProcess/test_generate_report.py` and
  `PostProcess/test_build_index_only_atomic.py`.
- **A population-level search on an index without the dict-less tiers says where its allele
  frequencies come from, and what `--per-sample` gives there.** On such an index both modes read
  the classic per-sample dictionaries, so a population-level search too reports each SNP with the
  `AF` that `add-variants` copied into them from the VCF: on the self-test panel above, 198 of its
  257 alt rows have a blank MAF. Its report said AC/AN over the panel all the same (the
  Allele-frequency basis row, the MAF note, the legend's MAF entry), as these texts did whatever the
  index. The Search mode row, as the banner, advised re-running with `--per-sample` for per-sample
  carriers, CONFIRMED cis phasing and exact joint allele frequency; the legend said that
  `--per-sample` computes the exact joint allele frequency and lists the exact cis carriers, and the
  caption of the top-1000 tables that it resolves the true cis haplotypes and carriers. On such a
  dataset `--per-sample` names the carriers only, with neither CONFIRMED cis phasing nor a joint
  allele frequency, and can still report a dense window by its greedy worst-case alignment.
  `complete-search` now records those datasets (`.untiered_datasets`, `.variant_datasets`) for any
  variant search, per-sample (the entry above) or population-level, and the web search job, which
  runs the search script itself, records them the same way. The population-level banner and the
  report's Search mode row say, after their `--per-sample` advice, what `--per-sample` gives on
  those datasets and how to get the tiers; the allele-frequency texts say what they say in a
  per-sample report; the legend's MAF and Observed entries and the caption say what `--per-sample`
  gives there. A sites-only dataset (one whose VCFs have no sample columns), to which a build
  without `--samplesID` writes no tiers either, is not one of those datasets, in the records, the
  banners or the report: with no carrier to name and no allele-frequency registry, its search
  reports none of its variants, in either mode. With the tiers this change leaves the banner and the
  report as they were, byte for byte (but for the order of tied rows, which the next entry changes
  in every report). Pre-existing: the allele-frequency texts have read so since 2.4.0, the banner
  and the Search mode row since 2.5.3, the legend's entries since 2.6.0 and the caption since 2.8.0.
  Covered by `PostProcess/test_generate_report.py`, `PostProcess/test_build_index_only_atomic.py`
  and `PostProcess/test_web_search_reuse.py`.
- **Rows of one score keep the table's order in the report's ranked tables and plots, and in the
  results page's plots.** The top-1000 by CRISPR-Bulge (`top1000_crispr_bulge.tsv` and its
  table), the top-1000 by CFD (`top1000.tsv` and its table) and the Section-2 plots' top-N were
  sorted with pandas' default sort, a quicksort, which is not stable: rows of exactly one score
  (common: identical aligned pairs at different sites score the same, and an out-of-domain
  CRISPR-Bulge score is -1) came out in an order that the whole table decided, so rows added
  elsewhere renumbered them; between two runs, 8 to 99 rows of `top1000_crispr_bulge.tsv` changed
  only their rank, each within an exact tie. These sorts are now stable, so tied rows keep the
  order of `integrated_results.tsv`. The self-test panel's `--per-sample` searches without and
  with the dict-less tiers (the searches above) differ by 5 rows (the known limit on an index
  without the dict-less tiers, under Changed):
  the 560 sites both reports hold came in another order at 282 places of
  `top1000_crispr_bulge.tsv` and 250 of `top1000.tsv`, and now come in the same order. On the
  search without the tiers, whose 565 rows hold 476 CRISPR-Bulge scores of -1 and 310 CFD scores
  of 0, the two tables put 477 and 483 rows at another rank than before, each inside its tie. Only
  the order of tied rows changes, and, where a tie spans the last row of a top-N, which of them it
  holds; no score changes, and no row leaves its tie. The recommended panel, sorted on seven keys
  at once (which pandas sorts stably), and the per-threshold tables, in the table's order, were
  already so and are unchanged. The results page's plots sorted the same way: the top-1000 plots of
  its Graphical Reports tab (by CFD, by CRISPR-Bulge, by fewest mismatches+bulges and by variant
  effect) and the Personal Risk Card's top-100 plots. They sort stably too now, so the top-1000
  plots put tied sites in the report's order: on the self-test panel's population-level search
  their rows of more than one mismatch+bulge, the rows the report keeps, came in another order than
  in the report's top-1000 tables at 547 (CFD) and 533 (CRISPR-Bulge) places, and now at none.
  Pre-existing since 2.4.0 (the report) and 2.2.0 (the results page's plots). Covered by
  `PostProcess/test_generate_report.py` and `PostProcess/test_top_plots.py`.

### Security
- **The web Settings page could be pointed outside `Settings/` and made to re-run a recorded
  command.** Retry, Show-full-log and the job-progress refresh built a path from the job id the
  browser sends back, so an id such as `../../x` reached outside `Settings/`, and Retry re-ran the
  `cmd.json` it found there through the shell. The page now accepts only ids of the exact form it
  issues and only directories inside `Settings/`, and Retry re-runs only a job its log shows as
  failed, never a maintainer-only publish while maintainer mode is off.
- **Genome archives are checked before they are extracted.** A genome `.tar.gz` uploaded in
  Settings, or fetched by `download --what genome --source url` (the Settings "Direct URL" source),
  was extracted with no check on its member names, so a crafted archive could write anywhere the app
  can (as root in the Docker image), including a job folder that Retry would then run. Every member
  is now checked first: an absolute or `..` path, a link, a device or a FIFO refuses the whole
  archive and nothing is written. Real genome archives (UCSC hg38 and mm39 chromFa) are unaffected.

- **The search form's genomic-sequence input passes nothing typed to a shell.** For a sequence
  given by BED coordinates, the sequence's `>` header and the sequence name on the coordinates'
  line went as typed into a shell command that ran `bedtools getfasta`: when Submit checked the
  form, as the base-editing window list was filled at each change, and when the search was
  launched. Characters a shell reads in either ran as commands, as the web app's user, which
  matters wherever the web app is served to other people. The header named the BED file written
  in the data folder, so a header holding a path wrote it elsewhere, and the index bedtools wrote
  beside the genome's FASTA was removed afterwards, one that was there before as well. bedtools
  now runs with no shell, on a BED file and a link to the FASTA in a private temporary folder,
  where it writes the index too: the header names no file, the sequence name must be that of a
  FASTA of the genome selected, and the genome an installed one. Pre-existing, in every earlier
  release. Covered by `PostProcess/test_web_shell_safety.py`.
- **Submit's launch of a search runs only what the form offers, and quotes each value it passes
  on.** A request can call the launch with any values, past Submit's check of the form: the
  genome, the PAM and the variant dataset name the folders and files the search reads, and the
  genome, the e-mail address and the number of mismatches went as sent into the shell command
  that starts the search, where characters a shell reads ran as commands. The launch now runs
  only a genome and a PAM that are installed, "Reference only" or a variant dataset the form
  offers for the genome, and whole numbers of mismatches and bulges, and it quotes each value of
  that command, which is unchanged for the values the form sends. Pre-existing. Covered by
  `PostProcess/test_web_shell_safety.py`.
- **A personal-assembly search takes only guides of the nucleotide codes a reference search keeps,
  and only a PAM and files the form offers.** Submit on the search form's Personal assembly tab
  wrote the guides of the PAM's length into the search's guide file as sent, upper-cased, and the
  search passes each guide of that file to a shell command: characters a shell reads in a guide
  ran as commands, as the web app's user, and a request can send that Submit any text. It now
  leaves out a guide holding a character other than those the Reference genome tab's Submit keeps
  of a guide (A, C, G, T and the IUPAC codes for two or three of them), as it leaves out one not
  of the PAM's length, rather than search a shorter one. A guide of those letters is searched as
  before; one holding an N is now left out too. That Submit searched, as sent, any PAM file and
  any folders and files for the individual's, outside the data folder too, and the search takes
  the PAM file's name, and that of a genome folder of `Genomes/`, into shell commands: it now
  searches only a PAM the form offers, with the files of the individual picked, as installed.
  Pre-existing, since 2.5.5. Covered by `PostProcess/test_web_shell_safety.py`.
- **The annotation a search applies is put together with no shell.** It is written as
  `Annotations/.active.<genome>.bed.gz`, and the name of a genome folder, which Settings took as
  typed and which can be put in `Genomes/` by hand, went into the commands that sort, compress,
  move and remove it, run through a shell, where characters a shell reads ran as commands. They
  now run with no shell. Pre-existing. Covered by `PostProcess/test_web_shell_safety.py`.
- **Settings refuses a name that CRISPRme would take into a shell command.** It took the name of
  a genome (typed, or that of the file uploaded), of a VCF dataset and of a nuclease with any
  character but a space, `+`, `/`, `\` and `..`, that of a file uploaded with any but `..`, and a
  genome download's URL as typed. CRISPRme takes these names into shell commands as they are (a
  search's post-analysis a genome's, a dataset's and a PAM file's, an index build a genome's and a
  dataset's, a genome download its own and the name its URL ends in), where characters a shell
  reads ran as commands, as the web app's user. Settings changes data in local mode only, which is
  how CRISPRme runs by default. It now refuses, and says why, a name that holds a blank, a
  character a sequence's name may not hold (`|`, `;`, `'`, `"`, `$`, `(`, `)`, `&`, `<`, `>`, a
  backquote or `#`), `*`, `?` or `[`, or that starts with `-` or `.`: any name it takes, the name
  a URL ends in, and that of a file uploaded, but for a personal-assembly bundle, whose file's
  name only says how it is packed. Pre-existing. Covered by
  `PostProcess/test_settings_progress.py`.
- **Remove result, on a search's status page, removes only that search's folder.** It removed the
  folder the page's address named, through a shell: the job id there could run commands, or name
  a folder elsewhere, outside the data folder too, which was removed. It now removes, with no
  shell, only a folder of `Results/` whose id has the form the search form gives its jobs.
  Pre-existing. Covered by `PostProcess/test_web_shell_safety.py`.
- **The results pages pass no value of a link or a table to a shell.** The guide, sample,
  chromosome and position a results link names, the guide and number of mismatches the results
  tables send back, a sample's name, as its VCF gives it, and the name of a search's results
  file, which holds the genome's, went into the shell commands that zip a table for download,
  draw the Graphical Reports and Personal Risk Card plots, and look up the targets at a
  position, where characters a shell reads ran as commands. Those commands now run with no
  shell, but for the look-up at a position, which now takes only a guide of the search, a
  position in digits and a chromosome name of letters, digits and `_.:,+=@%` (for another it
  says "The selected position does not exist"), and the results pages read only a folder of
  `Results/` whose id has the form the search form gives its jobs. Pre-existing. Covered by
  `PostProcess/test_web_shell_safety.py` and `PostProcess/test_web_results_links.py`.
- **A job's status and results pages read, write and remove only that job's folders.** These
  pages take the job id from their address, which a client can set to any text, in local mode
  and on a website alike, and joined it as it was into the paths of the files they use: an id
  holding a path reached a folder elsewhere, outside the data folder too. Remove result of a
  personal-assembly search removed that folder, and the haplotype folders its `.Params.txt`
  names, joined the same way; Show full log, and the status of a personal-assembly search, read
  the log files there and showed them; the opening of a job's pages read its `.Params.txt`
  there; and the results pages wrote the table filter they keep (`.dropdown.json`) there, and
  their tables, sample and population lists and download links read the files there. Each now
  takes only a folder of `Results/` whose id has the form the search form gives its jobs, as
  Remove result of a search does (above), and otherwise changes nothing, shows no log, or says
  that there is no such job. History, which lists every search of `Results/`, shows one named
  otherwise (a command-line search's `--output` may be) with no link, and says why its pages do
  not open and what to do (`docs/crisprme_web_interface_user_guide.md`). Pre-existing. Covered
  by `PostProcess/test_web_shell_safety.py` and `PostProcess/test_history_page_assembly.py`.
- **Remove result removes only a search its status page offers it for: one that failed.** A
  search's status page offers Remove result once the search has failed, and a personal-assembly
  search's offered it once it had failed or was reconciled, but the button's request, which a
  client can send for any job, removed the search of the page's address whatever its state: a
  finished, running or queued search, and, through a personal-assembly search's button, a
  search of either kind. History lists every search in local mode, which is how CRISPRme runs by
  default, and on a website a search's link names it. Each now removes only a search in a state
  its page offers it for, and otherwise changes nothing, and a personal-assembly search's page
  offers it, as a search's does, once the search has failed: not once it is reconciled, which
  had anyone with a finished search's link remove it. Pre-existing. Covered by
  `PostProcess/test_web_shell_safety.py`.
- **Remove installed data, in Settings, removes only an item it lists.** It took the item as a
  request sent it, and a name of `..` named the data folder (or, through a folder of it that is a
  link to other storage, the folder there that holds the link's target), and `.` or no name the
  folder of every item of that kind: all of it was removed, every search's results with the data
  folder. It now measures and removes only an item the card lists, and says another is not
  found. Settings changes data in local mode only, which is how CRISPRme runs by default.
  Pre-existing, since 2.2.0. Covered by `PostProcess/test_settings_progress.py`.
- **A VCF upload in Settings goes only into a dataset uploaded or downloaded there, and takes a
  dataset's own files only.** An upload into a dataset registered as a server folder was written
  through the registration into that folder, under any file name, a new file or one replacing a
  file there: a request could write any file into any folder the web app's user can write. A
  registered folder is now read where it is and nothing is uploaded into it, and an upload takes
  `.vcf.gz` files and their `.tbi` or `.csi` index only (`docs/SETTINGS_DATA_MANAGER.md`).
  Pre-existing, since 2.2.0. Covered by `PostProcess/test_settings_progress.py`.
- **Settings publishes no index; an index is published from the command line.** With a Hugging
  Face token in the web app's environment (maintainer mode), Settings' Publish took any index
  name, and `publish-index` archives the folder that name leads to, beside it, and uploads the
  archive with that token to the shared repository, over a file of the same name there: a name
  holding a path had any folder of the server archived and uploaded. Taking only an index its
  list offers did not bound that, as a request has the list offer what it installs through the
  page: a VCF dataset of any server folder registered, or of a VCF uploaded, and its index
  built, whose archive holds the dataset's per-sample dictionaries and sample list. Settings now
  publishes nothing, and Retry runs no publish an earlier version started; in maintainer mode
  the page says to publish with `crisprme.py publish-index`, which is unchanged
  (`docs/SETTINGS_DATA_MANAGER.md`). Pre-existing, since 2.2.0. Covered by
  `PostProcess/test_settings_progress.py`.
- **Settings builds an index only of a genome, PAM and VCF dataset its card offers.** "Build an
  index locally" took them as a request sent them, and a path in one built an index of a folder
  outside the data folder. Pre-existing, since 2.2.0. Covered by
  `PostProcess/test_settings_progress.py`.
- **A personal-assembly bundle names its own files only.** The genome folder, chain and
  chromAlias file of each haplotype are paths its `metadata.json` gives, which an imported archive
  brings, and they were taken as they were: a bundle naming files and folders outside its own
  folder was imported, its individual offered as complete, and its search read them, its results
  holding what it found there. Such a bundle is now refused, and one imported before is listed
  as incomplete and not offered (`docs/crisprme_web_interface_user_guide.md`). Pre-existing,
  since 2.6.0. Covered by `PostProcess/test_personal_assembly.py` and
  `PostProcess/test_web_shell_safety.py`.
- **Remove of a personal assembly in Settings removes that bundle's folder, and of a pairing of
  the older layout its own markers only.** Settings listed a bundle under the individual its
  `metadata.json` names, which an archive imported there brings: one naming another individual
  took that one's place in the Individual picker and the Remove card, and one naming an
  individual with no folder was removed as a pairing of the older layout, by the files named
  after the assembly names the bundle gives, outside the data folder too. A bundle is now listed
  under the name of its folder, as `assembly-search --assembly-individual` takes it, and only a
  pairing of the older layout is removed as one (`docs/crisprme_web_interface_user_guide.md`).
  Pre-existing, since 2.6.0. Covered by `PostProcess/test_personal_assembly.py` and
  `PostProcess/test_settings_progress.py`.
- **The search form reads only what it offers.** The callbacks that fill in and check the form
  (the variant datasets offered for a genome, the analysis modes, the bulge options and the note
  under them, and Submit's check) took the genome, PAM and variant dataset a request sends into
  the paths of the folders and files they list and read: a path in them reached outside the data
  folder, and what was there changed what they answered, in local mode and on a website alike.
  They now answer for a value the form does not offer as for none, and Submit lists a variant
  dataset that is not installed for the genome, as it does a genome or PAM that is not installed.
  Submit's check of a dataset of one multi-chromosome VCF, new in 2.8.1, looks for its variant
  index with the PAM file of an installed PAM only, too. Pre-existing. Covered by
  `PostProcess/test_web_shell_safety.py`.
- **The indel steps of a search pass no chromosome name of a variant dataset to a shell.**
  A search with bulges takes each chromosome name of a variant dataset, read from the CHROM
  column of its VCFs (or from the per-chromosome indel logs named after it), into the shell
  commands that search and merge the indel off-targets and run the indel post-analysis, where
  characters a shell reads ran as commands, as the web app's user. A VCF dataset added in
  Settings carries its own CHROM column, which this did not check, and Settings changes data
  in local mode only, which is how CRISPRme runs by default. The indel search and its
  post-analysis now refuse a chromosome name that holds a blank or a character a sequence's
  name may not hold (the same characters Settings refuses in a name, above), and say so; a
  real chromosome name holds none, so a normal dataset is searched as before. Pre-existing.
  Covered by `PostProcess/test_indel_empty_chromosome.py`.
- **The post-analysis of a search passes no FASTA file's name to a shell, and a personal-assembly
  bundle brings only FASTA files named as a search can take them.** The post-analysis takes the
  name of each FASTA file of the genome folder searched, as its chromosome's, into shell
  commands as it is, where characters a shell reads ran as commands, as the web app's user. A
  genome added in Settings has its files named after their sequences, whose names are checked,
  but a personal-assembly bundle imported there brought its genome folders with the names its
  archive gives, which were not, and Settings changes data in local mode only, which is how
  CRISPRme runs by default. A bundle holding a FASTA file whose name holds a blank or a character
  a sequence's name may not hold (`|`, `;`, `'`, `"`, `$`, `(`, `)`, `&`, `<`, `>`, a backquote or
  `#`) is now refused, and the import says why; the post-analysis refuses such a name too, and
  says so, and runs its step for each chromosome with no shell. A chromosome's off-targets are
  kept only from the file named after its sequence, whose name holds none of these, so a normal
  genome or bundle is searched as before. That step also looked a chromosome's off-targets up
  with its name as a shell word, where `*`, `?` and `[` (an HLA allele's name holds `*`) made a
  pattern of the files of the folder it runs in, outside the data folder, which were then read:
  it now looks the name up as it is. Pre-existing (bundles since 2.6.0). Covered by
  `PostProcess/test_personal_assembly.py`, `PostProcess/test_settings_progress.py` and
  `PostProcess/test_web_shell_safety.py`.
- **The results pages' tables bind the values of a link, a table and a form to their queries of
  a search's database.** The guide and sample of a results link, the guide and numbers of
  mismatches and bulges of a Show Targets link, the chromosome and positions typed in Query
  Genomic Regions, the guide of the summary table's row and a sample's name, as its VCF gives
  it, went as they were into the SQL that reads a search's results, and Custom Ranking wrote the
  columns it groups by, the order and the thresholds of its form into its SQL too: a quote in
  such a value ended the text it was written in, and the rest was read as SQL, which could widen
  the query, on the search's own database, or end it in an error. Each value is now bound to
  the query; Custom Ranking takes only the columns, orders and thresholds its form offers, and
  the positions of a region and the numbers of a link are whole numbers. A sample whose name
  holds a quote, whose table and Personal Risk Card failed, now has them. Pre-existing. Covered
  by `PostProcess/test_web_shell_safety.py`.
- **Two download links of the results pages look only for a file of their search's folder.**
  The Summary by Sample and Show Targets links offer their zip once it is there, under a name
  the page gives, which a client can set to any text, and they looked for it wherever that name
  led, outside the data folder too: whether a file was there showed in their answer, though
  nothing was served (the download route serves files of `Results/` only). They now look only in
  the search's folder, as that route would serve the file, and answer for any other name as for
  a zip not made yet. Pre-existing. Covered by `PostProcess/test_web_shell_safety.py`.
- **A saved e-mail password goes only to the mail server it was saved for.** Settings' Email
  notifications kept the saved password when a save named another server, port, SSL setting or
  sender address with the password field empty, as the page shows it, and the notification a
  search sends at its end logs in to the server saved, as the sender saved, with that password:
  a request, which can save any server in local mode (how CRISPRme runs by default), had the
  password sent to a server of its choosing. The password of `CRISPRME_SMTP_PSW` went the same
  way to a server the settings named with no password of their own. A save that changes any of
  the four now asks for the password again, and `CRISPRME_SMTP_PSW` is used with the default
  server (`smtp.gmail.com`) only (`docs/crisprme_web_interface_user_guide.md`). Pre-existing,
  since 2.2.0. Covered by `PostProcess/test_web_shell_safety.py`.
- **The archives the web app unpacks go in with safe modes, owned by the user unpacking
  them.** A genome `.tar.gz` uploaded in Settings or fetched from its Direct URL, a
  personal-assembly bundle, and a downloaded index, genotype store or build-inputs kit were
  unpacked with the mode bits and the owner each member of the archive gives: a setuid or setgid
  file, and, where the web app runs as root (the Docker image does), any owner the archive
  names, went into the data folder, which `docker run -v` mounts from the host, where a setuid
  file runs with its owner's rights. Each file now goes in with no setuid, setgid or sticky bit
  and no write for others than its owner, owned by the user unpacking it (tarfile's `data`
  filter, or the same done by hand on a Python before 3.11.4), and a member refused before (an
  absolute or `..` path, a link, a device, a FIFO) is still refused. A zip archive keeps no mode
  or owner when Python unpacks it, as before. Pre-existing. Covered by
  `PostProcess/test_settings_progress.py`, `PostProcess/test_genome_layout.py`,
  `PostProcess/test_personal_assembly.py` and `PostProcess/test_index_bundle.py`.
- **A search's e-mail notification goes to the one address typed, and links to the job by the
  server's own address.** Submit took any text holding an `@` as the address: a comma-separated
  list had one search notify every address on it, through the mail account saved in Settings,
  and a line break, which a request can send though the field holds one line, set the link of
  the e-mail sent. That link was made of the page's address as the request gave it, which a
  request sets to anything (and the one a browser gives lost its `//` there). Submit now takes
  one plain address, as `name@example.org`: no list, display name, comment, blank or line break,
  and no more than the 254 characters an address can have, counted before the address is read
  (the field is checked at each change of it, and reading a much longer value, which a request
  can send, took the server seconds). The field turns red for another one, and the search runs
  without a notification, as with no address. The link is the address the job's status page
  shows (in local mode `http://127.0.0.1:8080`) with the job's id. Pre-existing. Covered by
  `PostProcess/test_web_shell_safety.py`.
- **A job's link no longer gives the e-mail address its search was submitted with.** The
  `/Results/` route serves the files of a job's folder to anyone with the job's link, and in
  local mode, which is how CRISPRme runs by default, History lists every job. It served
  `email.txt`, which holds the address (and that of each search sent to the job as identical to
  it), and the search printed the address into its log (`MAIL: <address>`, then `EMAIL SENT to
  <address>`), which the status page's Show full log shows. The route now serves no `email.txt`,
  the search is not passed the address (its log says `MAIL: email.txt` for a notification,
  `MAIL: _` for none), and what the notification prints names no address, not even in a mail
  server's refusal. Notifications are sent as before; the log of a search run by an earlier
  version keeps its line. Pre-existing. Covered by `PostProcess/test_web_shell_safety.py`.
- **The Personal assembly tab's Submit takes whole numbers of mismatches and bulges, as its form
  offers them, before it writes anything.** It wrote the mismatches and bulges a request sends
  into the new search's `.Params.txt` as they were, a line break too, and only then converted
  them to numbers: a value that is not one left a job folder that never ran, listed as in queue,
  which no page removes, one for each such request; and a number the form does not offer was
  searched. It now takes 0 to 6 mismatches, the DNA and RNA bulges the dropdowns offer for the
  genome, PAM and variant dataset selected (0 to 2, more where an installed reference index is
  deeper, fewer where a variant dataset's index has fewer), and a Max edits of 1 to the
  slider's maximum where that governs (10, or the mismatches and bulges added where that is
  more), and otherwise says which is wrong, with nothing written. Pre-existing, since 2.5.5.
  Covered by `PostProcess/test_web_shell_safety.py`.
- **The Reference genome tab's Submit checks the Max edits value before it makes the job
  folder.** With Advanced options closed, where the Max edits slider governs, Submit converted
  the slider's value to a number only after it had made the job folder and written its first
  files: a value that is not a number, which a request can send, left a job folder that never
  ran, which History does not list, one for each such request. It now takes a whole number of
  the slider's range there, as the Personal assembly tab's Submit does, and runs nothing for
  another. Pre-existing, since 2.2.0. Covered by `PostProcess/test_web_shell_safety.py`.
- **What stays as it is.** A search's results TSVs, and their zips, hold the values they report
  as they are: an annotation label of a BED added in Settings, or a sample name or variant ID of
  a VCF dataset added there, that starts with `=`, `+`, `-` or `@` is a cell a spreadsheet may
  take for a formula. Escaping such cells would change the content of every TSV, so open them
  as text in a spreadsheet when that matters. Two features of Settings, which changes data in
  local mode only, are for whoever runs the server: Add a VCF dataset's "Register a server
  folder" registers any folder the web app can read as a dataset, and Add a reference genome's
  Direct URL has the server fetch any `http(s)` address. The online version of the web app
  disables both, with every other change Settings makes.

## [2.8.0] - 2026-10-24

### Added
- **Reference-sequence score columns + aligned spacer in the curated tables.** The top-1000 tables and
  every curated download TSV gain `CFD_ref` and `CRISPR-Bulge_ref` — the score of the REFERENCE sequence
  at each site, shown beside the ALT/worst-case score so a reviewer sees how much a variant moves each
  score — and an `Aligned_spacer+PAM` column placed immediately before `Aligned_protospacer+PAM`, so the
  guide and protospacer read as a pairwise alignment (bulge columns as `-`). `CRISPR-Bulge_ref` is gated
  like the CRISPR-Bulge column (shown only when CRISPR-Bulge was computed).
- **CRISPR-Bulge sensitive tier (benchmark 95%-recall operating point) in the Section-4 threshold
  table + a `crispr_bulge_gt_0.tsv` download.** The CRISPR-Bulge candidate-count table shows
  `≥ 0.5 / ≥ 0.2 / ≥ 1.9e-4 (95% recall)` — the orphan `≥ 0.1` tier is replaced by the **sensitive
  operating point** the recommended panel keys on: the threshold that recovers ~95% of validated
  off-targets on the 40-guide held-out benchmark (point 1.9e-4; guide-bootstrap 95% CI [5.8e-6, 3.1e-3];
  selectable via `CRISPRME_CB_RECALL_TARGET={90|95|99}`, single source of truth in `cb_operating_point`).
  The matching subset is bundled as a download, consistent with the risk-card sensitive row. The file
  key stays `crispr_bulge_gt_0.tsv` (stable download/web identifier).
- **CRISPR-Bulge scores are written at full precision (`{:.6g}`) instead of 3 decimals.** The sensitive
  default (1.9e-4) is below the old 3-decimal display floor (5e-4), which would have silently rounded
  ~7% of validated off-targets to `0.000` and dropped them from the sensitive tier (recall 0.93→1.00 on
  the benchmark). Full precision across the population/per-sample and indel scorers makes the operating
  point representable. CFD display is unchanged (3dp; its tiers are ≥0.2/≥0.5, far above the floor).

### Changed
- **CFD now penalizes bulges by position (Doench et al., 2016 gap matrix), instead of ignoring them.**
  CFD's score tables include position-weighted DNA-bulge (`r-:dX`) and RNA-bulge (`rX:d-`) factors, but
  the DNA-bulge factors were never applied: the scorer realigned a DNA-bulge target by trimming the 5'
  end, which collapsed the gap to a table position that has no entry, so every DNA bulge — and every
  bulge at the two undefined terminal columns — contributed a factor of 1.0 (no penalty). A bulge
  immediately adjacent to the PAM (maximally disruptive) therefore scored the same as no bulge
  (e.g. a chr19 site scored CFD 0.87 with a PAM-proximal DNA bulge, while CRISPR-Bulge scored it 0).
  CFD now scores the alignment as displayed — the extra genomic base of a DNA bulge is removed so the
  20 guide bases keep their true Cas9 positions (this also fixes a mispairing in the old 5'-trim), and
  the position-weighted gap factor is applied at the bulge's real position, with the two undefined
  terminal columns extrapolated (lenient at the PAM-distal 5' tip, abolished at the PAM-proximal
  junction). Mismatch-only sites and in-range RNA bulges are unchanged (bitwise); only previously
  unpenalized bulges move. The same position-aware scoring is applied across every CFD path (the
  population and per-sample analyzers, the indel analyzer, the two-pass worst-case screen, the
  standalone target scorer, and the factorized fast-mode scorer). A ≥2-bp bulge (opt-in `--bDNA`/
  `--bRNA ≥ 2`, outside the single-bulge calibration domain) applies the position factor per looped-out
  base; see METHODS §3. The deployment calibration (isotonic P(real), AUPR, precision/recall) was refit
  on the re-scored 2.94M-site benchmark and the report's PR curves regenerated, including a new
  bulge-stratified panel embedded in the risk-card modal. Measured effect: a per-site correctness fix,
  not a bulge-ranking gain — overall AUPR unchanged (0.168; the benchmark is mismatch-dominated) and
  CFD's bulge-only AP stays at the floor (≈0.01 vs CRISPR-Bulge ≈0.25), but removing the PAM-proximal
  over-call drops ~9,000 spurious high-CFD bulge calls at CFD≥0.2 (precision 0.006→0.007; at CFD≥0.5
  0.05→0.085). It reinforces the recommended-panel logic (CRISPR-Bulge ranks bulges; CFD rescues a
  single-bulge site only at high confidence) rather than changing it.
- **Context-aware default analysis mode: per-sample on a genotyped+phased index.** With no mode flag,
  `complete-search` now auto-selects **per-sample** (CONFIRMED cis phasing + named carrier samples +
  exact joint AF) when the variant index is genotyped **and phased** (e.g. the default HGDP+1000G
  panel), and **population-level** otherwise (sites-only / unphased / hybrid / reference-only). The
  index `data_type` is read from the Phase-2.1 registry manifest. New **`--population-level`** flag
  forces the fast worst-case screen (opt out of per-sample on a phased index — recommended on a very
  dense / high-edit / genome-wide search); `--per-sample` still forces resolution; the two are mutually
  exclusive. The web Analysis-mode selector mirrors this (defaults to per-sample on a phased panel). A
  one-line notice prints the auto-selected mode and how to override. Rationale: phased panels are built
  for exactly this resolution, so the richest, most honest result is the default where it is tractable.
- **The recommended validation panel (report Section 4) selects on a principled sensitive operating
  point (benchmark 95%-recall), not an ad-hoc `> 0`.** The panel hard-includes
  `(CRISPR-Bulge ≥ 1.9e-4) ∪ (mm+b ≤ 2) ∪ (CFD ≥ 0.2 at 0 bulges) ∪ (CFD ≥ 0.5 at 1 bulge) ∪
  (clean 0-mismatch bulge) ∪ must-includes` — making the shipped `panel_top100.tsv` *be* the recommended
  default panel rather than a CFD-centric subset. The CRISPR-Bulge sensitive threshold is the **95%-recall
  operating point** on the 40-guide held-out benchmark (CB cannot rank bulges: bulge=1 AP ≈ 0.02 vs ≈ 0.25,
  so it is the primary axis); the CFD rescue is sensitive off-bulge (≥ 0.2) but requires high confidence
  (≥ 0.5) on single-bulge sites where CFD is an extrapolation; ≥2-bulge CFD-only sites are kept-and-demoted
  (uncalibrated for both scores), never dropped. One consistent threshold message now runs across the risk
  card, the "how to read this" modal, the Section-4 methods note, the score glossary, and METHODS §3.5.
  Why a principled cutoff and not literal `> 0`: CRISPR-Bulge assigns a tiny non-zero score to ~every site
  (99.9% of benchmark negatives fall below 1.9e-4), so `> 0` would list essentially the whole genome.
  95% recall is the sensible trade — for the ACTGA/NRG worked example (189,957 candidate loci) it yields
  162 off-target validation loci (90% → 58; 99% → 1,158; the shipped crispr_bulge_gt_0.tsv tier); pushing from 95% to 99% recall is ~7× the sites because the
  last few percent of true off-targets sit in the score's noise floor. Framed as a risk/validation-size optimization, not a
  recall guarantee; recall above ~95% is reachable (selectable) but the list grows steeply.

### Fixed
- **Reference-only search on a read-only install no longer dies on the `vuoto.txt` placeholder.**
  The serial annotation-index pre-build (the flock-race fix) called `load_annotation_bed()` directly
  on the annotation file, bypassing the empty-annotation guard; for a reference-only search that file
  is the empty `vuoto.txt` placeholder, which `pysam.tabix_index()` bgzips in place and removes —
  consuming it, so the later gene-annotation step's `cp vuoto.txt` failed and aborted the search (and
  the write fails outright on a truly read-only install / Apptainer SIF). `load_annotation_bed` now
  returns `None` for `vuoto.txt` (never indexes the placeholder) and the pre-build skips it
  (`test_annotation.test_vuoto_placeholder_never_indexed_or_consumed`; release trap T-38).
- **The "Observed" cell no longer reports a misleading raw carrier count for population-level,
  multi-variant off-targets.** A dense-window site that stacks N variants into one worst-case
  protospacer previously showed e.g. `128 carriers`, which reads as "128 people carry this
  off-target" — but in the population-level (unphased) default that number is the **union** of
  samples carrying ≥1 of the N variants, and the stacked combination may exist on no single
  haplotype (a possible chimera; the row's own low joint AF gives it away). It now reads
  `128 carriers (>=1 of 12 vars, poss. chimera)`. A single-variant site still reads `N carriers`, and
  under `--per-sample` (phased, exact cis set) it reads `N cis carriers`. Applies to the in-report
  table and the download TSVs (one shared cell).
- **The per-site "Observed" modal/caption no longer calls population-level reconstructions
  "observed haplotypes."** In the population-level (unphased) default a site reached by several
  variant combinations now reads `N variant combinations (worst-case)` (modal), `N other variant
  combinations` (link), and the caption spells out that these are reconstructed from the observed
  variants and are unphased — "run `--per-sample` to resolve the true cis haplotypes and carriers."
  Under `--per-sample` the wording stays `observed haplotypes` (genuinely resolved/phased). Mirrors
  the carrier-count fix one level up.
- **`--per-sample` searches no longer fail at the annotation stage on Docker Desktop for Mac/Windows.**
  The post-search step annotates three target files in parallel, each building the same tabix index;
  `flock` is non-functional on VM-backed bind mounts (virtiofs/9p → ENOTTY), so the concurrent builds
  raced, corrupted the index read, and tripped the stderr-fatal gate — killing the whole search at the
  final stage with a misleading "file may be corrupt, re-download". Fix: pre-build the tabix index once,
  serially, before the parallel annotators (they then only read a complete index), and tolerate a
  `flock` that errors on such filesystems. Linux/cluster (working `flock`) was unaffected.
- **Transient truncated reads of the annotation no longer abort a search.** `load_annotation_bed` now
  retries the BGZF-EOF guard + index build + open with a short backoff (filesystem read-after-write lag
  on virtiofs/NFS), declaring the file corrupt only after the view fails to settle (+ 4 regression tests,
  now wired into CI).

### Documentation
- Troubleshooting entries for two CLI first-run messages a newcomer can hit: a guide needing `NNN`
  PAM-padding (23 nt), and the "output folder not empty" a validation-aborted run leaves behind.

### Removed
- Retired the standalone 1000G-2021 index (`NRG_3_hg38+hg38_1000G2021` + genotype companion) —
  superseded by the default HGDP1kGP (which includes the jointly re-phased 1000G-2021 samples);
  deleted from HuggingFace (26 GB reclaimed), rebuildable from the retained `hg38_1000G_2021`
  source. The `hg38_1000G_2021` source dataset remains (a mega + HGDP1kGP input).

## [2.7.10] - 2026-10-22

### Added
- **Top-of-report off-target risk summary (replaces the aggregated specificity score).** The report
  now opens with a per-scorer risk card: for CFD and for CRISPR-Bulge separately (never blended), the
  count of ≤1-gap off-target sites in each score band and a **calibrated expected number of true
  off-targets** with a coverage-valid 90% range, plus a qualitative note that a deployed guide's own
  off-target propensity (unknown, and not given a specific multiplier) can shift the count further.
  Estimates come from
  an isotonic score-to-probability calibration fit leave-one-guide-out on 359 experimentally confirmed
  off-targets across 46 guides (Tsai 2015, Refined TrueOT, Chen 2017, Listgarten 2018; Zenodo
  10.5281/zenodo.10902445); held-out AUPR 0.168 CFD / 0.613 CRISPR-Bulge; the range is a two-level
  guide-cluster bootstrap with a negative-binomial between-guide overdispersion term, validated
  per-held-out-guide to about 90% coverage. A CSS-only "How to read this" pop-up (no JavaScript, so the
  report stays self-contained) explains the two scorers and shows the precision-recall curves. New
  `PostProcess/offtarget_calibration.py`, `PostProcess/risk_card.py`, and `PostProcess/calibration/`
  (bundled isotonic maps + bootstrap ensemble + per-band overdispersion). The recommended validation
  panel reconciles with the card: its CFD tiers use the SAME cut points (≥ 0.5, ≥ 0.2), each showing
  the all-gaps assay count with the ≤1-gap calibrated subset (the card's domain) in parentheses, plus
  a bridge note; the wider CFD ≥ 0.05 net stays a bundled download referenced in the note. The MM/B
  matrix legend moved to a full-width band below the summary grid (flowing in columns) for a more
  compact page. Full method, provenance, and the statistician/clinician/genome-editor sign-off in
  `docs/offtarget_risk_summary_METHODS.md`.

- **Own implementation of the CFD score** (Doench et al., *Nat. Biotechnol.* 2016) in
  `PostProcess/cfd_score.py`, with the mismatch and PAM penalty tables as reviewable JSON
  (`cfd_mismatch_scores.json`, 392 keys; `cfd_pam_scores.json`, 16 keys) and a committed generator
  (`scripts/generate_cfd_tables.py`, with a `--check` table-validation mode). It is now **the**
  production CFD scorer: the SNP, INDEL, fast-mode and `targets-scoring` paths all score through
  `cfd_score.cfd` via the position-aware `bulge_cfd_penalty.cfd_score_bulge_aware`, and the previous
  per-module scorer (three `calc_cfd` copies + their helpers) and the binary `.pkl` penalty tables
  have been removed. Output is **bit-for-bit identical** to prior releases' CFD: a committed golden
  fixture (`cfd_golden.tsv.gz`, 6,132 cases spanning mismatches, DNA/RNA/terminal/PAM-proximal bulges,
  every gap key, IUPAC and non-canonical PAM) is reproduced exactly (raw IEEE-754) by
  `test_cfd_cleanroom_equiv`, which also checks clean-room internal consistency and the published
  Doench anchor values.

- **`crisprme.py targets-scoring` — score a supplied LIST of off-target sites** (no genome search).
  Takes Cas-OFFinder output (`--casoffinder`, schema auto-detected) or a generic TSV with an explicit
  column map (`--columns guide=..,dna=..,chrom=..,pos=..`) and annotates each site with the **same**
  CFD and CRISPR-Bulge calculations a normal CRISPRme+ report uses (the shared clean-room
  `cfd_score.cfd` via `cfd_score_bulge_aware`; CRISPR-Bulge via the `cbulge` env, `-1.0`
  when absent). With `--index-path` it adds a per-site **variant carrier overlay**: the variants
  overlapping each site's protospacer+PAM window and, per population dataset, their allele frequency +
  carrier count (read from the index's `Dictionaries/registry_<vcf>` tier). Enables scoring
  externally-nominated sites (e.g. non-canonical-PAM hits) without building a new index. New module
  `PostProcess/targets_scoring.py` + `PostProcess/test_targets_scoring.py` (wired into unit-tests CI).

- **Full-report opt-in surfaced on every entry point.** The slim report (above) can now be upgraded to
  the complete self-contained bundle from anywhere: `complete-search --report-full` makes the
  automatically-generated end-of-search report full (threaded via `CRISPRME_REPORT_FULL` → the shell's
  `generate_report.py --report-full`), the standalone `generate-report` CLI gained the `--report-full`
  flag (its `main()` now parses and threads it — previously only the Python `build_report(report_full=…)`
  API honored it), and the **web submission page** gained a *Report options → "Include the full report"*
  checkbox (present on every search tab, including Personal assembly) that sets the same env var. New
  `test_cli_main_report_full_flag_threads_to_bundle` covers the CLI→bundle path.

- **`observed_haplotypes.tsv` report companion — every in-budget haplotype per multi-haplotype site.**
  The per-cluster representative in `integrated_results` necessarily collapses a dense/multi-haplotype
  site to ONE headline row; this bundled companion lists **each** distinct observed variant haplotype
  at any site with ≥2 of them — its variant set, rsIDs, mm/bulges, **both** scores (CFD **and**
  CRISPR-Bulge), origin, AF, and named carriers — so a reviewer sees the full set a site contributes
  (serving the CFD-ranked **and** the CRISPR-Bulge-ranked views). Report-layer only (built in
  `generate_report` from the representatives + the alt-alignments file, merged per `(site, variant-set)`
  across axes); bundled in the SLIM report. New `PostProcess/observed_haplotypes_companion.py`.

### Changed
- **Performance: observed-haplotypes sidecar cuts the per-sample report render ~35%.** The report's
  clickable observed-haplotype modals were built by re-scanning the whole (30+ GB) alt-alignments
  table every render, even though only the alt-origin rows matter. The search now pre-reduces that
  table once (`make_oh_sidecar.py`, new STEP 8a) into a small `*_observed_haplotypes_raw.tsv` sidecar
  (alt-origin rows only — a strict superset of what the report keeps), and the report reads the sidecar
  instead. Measured on a 6,1,1 `--per-sample` run: 51.3M → 2.93M rows (31.5 GB → 8.9 GB), render
  ~25 → ~17 min, and `observed_haplotypes.tsv` is **byte-identical** (the report re-applies its exact
  per-row filter + clustering) with the prioritized top-1000 unchanged. A small zipped sidecar is kept
  after cleanup so standalone `generate-report` re-renders stay fast; older result dirs with no sidecar
  fall back to the full alt scan. New `test_make_oh_sidecar.py` + a byte-identity guard.

- **Recommended validation panel: domain-aware CFD hard-include with ≥2-bulge demotion.** The panel
  now hard-includes a site on CFD only within CFD's calibrated domain (CFD ≥ 0.5 **at ≤1 bulge**). A
  site that needs **≥2 bulges** and is high on CFD alone — where CFD is an uncalibrated over-call and
  CRISPR-Bulge is N/A — is **kept in the panel but *demoted*** (ranked after every reliable
  hard-include) rather than forced to the top on an untrustworthy score, and it is never dropped: a
  ≥2-bulge off-target can still be real (the benchmark contains no ≥2-bulge examples, so its risk is
  *unknown*, not zero) and only the user can decide what to assay. The count of such demoted sites is
  surfaced in the panel note even on a CFD-only run; the unconditional pure-bulge hard-include
  (0 mismatches, ≥1 bulge) is unchanged. The Section-7 CFD glossary tooltip and the in-report Methods
  note were updated to match, with regression tests pinning both the saturated-regime demote behaviour
  and the glossary wording.

- **`complete-search` now cleans up bulky intermediate files by default** (new `--keep-intermediates`
  to retain them). Once the finalized `*_integrated_results.tsv` and the report are produced, the
  pre-integration working files — the merged `bestMerge`/`altMerge` tables, the raw
  `all_results_with_alternative_alignments.tsv` (the `.zip` is kept), and the per-chromosome
  population summaries — are removed, reclaiming ~15 GB on a genome-wide run (measured on a 5+1+1
  `--per-sample` run). **Kept either way:** `integrated_results.tsv`/`.zip`, the `report.zip`, the
  alt-alignments `.zip`, the per-chromosome co-occurrence / high-variant-density sidecars (so a later
  `generate-report --report-full` can still rebuild those bundles), the per-guide/per-sample
  summaries, and the sqlite `.db` web results-page index (removing it would break browsing the job in
  the web interface). Gated by `CRISPRME_KEEP_INTERMEDIATES`.

- **`assembly-search` coordinate lifting now uses the `pyliftover` library** instead of an external
  liftOver binary. `pyliftover` replaces `ucsc-liftover` in `environment.yml`/`Dockerfile`, so the
  image no longer carries that binary and `assembly-search` works out of the box. Point-lifting
  behaviour is unchanged (per-endpoint target coordinate + strand; a point covered by more than one
  chain, or none, is left unmapped); chain files are still passed explicitly via `--chain-paternal` /
  `--chain-maternal` (nothing is fetched). Added a `THIRD_PARTY.md` attribution file for bundled
  components (CRISPR-Bulge, impg, pyliftover — all MIT).

- **The shareable report (`report.zip`) is now SLIM by default.** It bundles the human-facing layer
  — `report.html`, the curated top-1000 (both scorers), the validation panel, the per-tier CFD/
  CRISPR-Bulge/mmb subsets, the indel+SNP co-occurrence, and the run manifest/Params — which stays a
  few MB and easy to share. The bulky full-data files (the complete raw `integrated_results.tsv.gz`,
  the full `snp_snp_cooc`, `variant_created`, and `high_variant_density_regions`) are now bundled ONLY
  with the new **`--report-full`** flag (gzipped when bundled — e.g. a ~300 MB `snp_snp_cooc` → ~23 MB);
  they always remain in the result directory regardless, so nothing is lost. On a real genome-wide
  5+1+1 `--per-sample` run this took the default report from **274 MB → ~5 MB**; `--report-full`
  reproduces the complete bundle. The slim report degrades its HTML gracefully (no download links to
  the excluded files). `crisprme.py generate-report --report-full` opts into the full bundle.

- **The slim report now size-gates the observed-haplotypes companion.** The
  `observed_haplotypes.tsv` sidecar (one row per distinct observed variant haplotype at every
  multi-haplotype off-target site) is tiny on a normal run and keeps shipping in the slim bundle; on an
  extreme dense search it can grow to ~GB and would otherwise bloat the slim/shareable report. It is
  now bundled in the slim report only while it stays under a size threshold (default ~25 MB, overridable
  via `CRISPRME_OH_SLIM_MAX_MB`); over the threshold it moves to `--report-full`, exactly like the other
  bulky full-data files. The full file is always written to the result directory regardless, so nothing
  is lost. On a 6+1+1 `--per-sample` genome-wide run this takes the slim report from ~442 MB to ~20 MB.
  The clickable per-site top-1000 modals (both scorers, every haplotype for each shown site) are
  unchanged either way; only the top-level download link/callout/note and the modal's download button
  degrade (the per-site haplotype table and a short "available via `--report-full` / in the result
  directory" note remain) when the companion is not in the slim bundle.

- **Web Contacts page:** added Ann Cirincione under the Pinello Lab, and reworded "Please send any
  comments to Luca Pinello only" → "…to Luca Pinello" (dropped "only").

- **Web form hides the "Analysis mode" selector for a personal-assembly search.** Population-level vs
  per-sample resolves genotypes across a multi-sample variant *panel*; a personal-assembly search
  works on one individual's own two haplotypes (no panel to resolve), so the control is irrelevant
  there. The tab-toggle callback now hides the Analysis-mode block when the Personal-assembly tab is
  active and restores it for the reference-genome tab.

- **Web form shows an annotation note.** The per-search annotation selector was removed earlier, which
  obscured that searches are still annotated by default. The form now carries a short note that results
  are annotated with the functional regions enabled in Settings → Annotations (DHS, ENCODE SCREEN cCREs,
  GENCODE, COSMIC by default) plus the closest gene, and that tracks can be toggled — or a custom
  annotation added — there. (No new control; discoverability only.)

- **Install-walkthrough corrections (#92, Ann Cirincione).** Cluster SSH port-forwarding guidance
  (the server binds `0.0.0.0` with no auth; both tunnel forms given inline); per-OS Docker memory
  (macOS slider / Windows `.wslconfig` / Linux no cap); and a **backwards `--max-total-edits` rule** —
  the docs said it "must be ≥ mm+bDNA+bRNA," which is actually how you *disable* the cap (default is 6
  = 4mm+1DNA+1RNA; setting it below the sum prunes bulged sites, by design). Plus reconciled the
  reference-only disk figure (~25 GB), de-hardcoded a `:v2.7.9` pin, and refreshed stale
  `1000G2021` → `HGDP1kGP` references.

### Removed
- **Removed the stale "odd-length degenerate PAM + bulges can crash the search engine (issue #105)"
  runtime warning.** It fired on the *default* PAM (`NRG` is odd-length and carries the
  partially-degenerate `R`), so it cried wolf on essentially every default search — about a CRISPRitz
  C++ crash that was fixed upstream. CRISPRme+ hard-pins CRISPRitz 2.9.0 on every install surface
  (Docker `crispritz_ref=v2.9.0`, `install_from_source.sh`, Bioconda `crispritz >=2.9.0`), so no
  supported install can run a vulnerable engine. The `docs/` note is reworded to historical.

### Fixed
- **Observed-haplotypes companion no longer blows up memory on dense per-sample searches.**
  The build loaded the entire `all_results_with_alternative_alignments.tsv` (30+ GB on a
  dense run) and materialized every row, exploding to ~140 GB. It now streams the file in
  200k-row chunks and, for the slim report, keeps only rows near the top-1000 displayed
  sites (whose per-site modals are the only consumers of the haplotype map), with a
  vectorized pre-filter so the giant file is scanned, not materialized. Peak memory drops to
  tens of GB and the pass is ~2.5x faster; the full all-sites companion is built only under
  `--report-full`. Output is byte-identical to the unscoped build for the displayed sites.

- **A samplesID file with a trailing blank line (or any blank/comment/short row) no longer aborts the
  run.** (Reported independently by @ManuelTgn, PR #105, from a real 4091-sample HGDP+1kGP run.)
  The per-sample summary and specificity-radar steps (`process_summaries.py`,
  `radar_chart_dict_generator.py`) indexed samplesID columns without guarding against short rows, so an
  ordinary trailing newline in the `--samplesID` file crashed the job with `IndexError: list index out
  of range` at the "Creating images" stage — **after** the full multi-hour search had completed. The
  samplesID consumers now skip blank, `#`-comment, and short rows; `submit_job` strips blank lines when
  building the working `.sampleID.txt` (central fix for every consumer); and the pre-flight validator
  now checks the resolved samplesID association files up front and WARNs (never errors) if a *data* row
  has fewer than the expected 4 columns (`SAMPLE_ID`, `POPULATION_ID`, `SUPERPOPULATION_ID`, `SEX`),
  naming the file and an example line so a genuinely malformed samplesID is caught before the search
  rather than hours into it. +4 `test_validate_inputs` cases.

- **Indel off-targets now carry their cis-phased co-occurring SNP(s) in the `Variant` column.** When an
  indel off-target's true haplotype is an indel **plus** one or more co-occurring, cis-phased SNPs, the
  `Variant` column (and the `observed_haplotypes` companion, which reads the same field) previously
  showed the indel **only** — the co-occurring SNP(s) were recorded solely in the per-chromosome
  `*.indel_snp_cooc.tsv` sidecar, never merged into the off-target row. The INDEL post-analysis now
  appends the co-SNP forward-strand variant tokens (`chrom_pos_ref_alt`, matching the SNP-path format so
  `resultIntegrator` parses and strand-corrects them identically), with the `rsID` and `MAF` lists kept
  1:1 token-aligned, and narrows the `Samples` column to the **exact cis carriers** (individuals carrying
  the indel AND every required SNP on the same phased slot). **Gated to CONFIRMED genotype-phased
  co-occurrence only** — the gate is the co-occurrence *phase* (derived from the index's on-disk phased
  genotype stores), **not** the search mode, so the enrichment applies equally to a population-level and
  a `--per-sample` search on a genotyped-phased index, and cannot fire on a sites-only index (no
  genotype store → that row is byte-identical to before). A PUTATIVE (unphased / sites-only / mega) call
  is left sidecar-only and does not touch the row, preserving the anti-chimera contract (never assert a
  haplotype no individual is confirmed to carry). Verified end-to-end on a genome-wide 4+1+1 `--per-sample` run: 369 indel
  off-targets gained their co-SNP(s) with CFD byte-identical and the carrier roster narrowed to the
  exact cis set (e.g. chr10:105008040, carrier HG03711: `chr10_105008061_ATG_A` →
  `chr10_105008045_G_C,chr10_105008061_ATG_A`); SNP-only rows, PUTATIVE rows, and non-cis co-locations
  (indel and SNP carried by different individuals — e.g. the top-1000 rank-13 at chr18:12386282, whose
  worst-case alignment uses a SNP its indel carrier lacks) are left untouched. Because the corrected cis
  carrier count feeds the most-carriers representative tie-break, at a few dense multi-allele indel/STR
  loci a different — still real — observed haplotype becomes the cluster representative (no score
  change; this removes a pre-existing chimeric over-count where a worst-case indel alignment had used a
  cis SNP that most of its reported carriers do not carry).

- **`--per-sample` no longer over-states dense-window off-targets (the "chimera" over-call).** In a
  high-variant-density window (>`CRISPRME_IUPAC_CAP` co-located variants) the per-sample path emitted a
  synthetic **cross-sample** worst-case representative whose carrier roster was the UNION of different
  individuals' best-per-column alleles — a haplotype **no single individual carries** — which, being
  highest-CFD, became the per-cluster headline and over-stated both risk and carrier count (observed in
  the wild as a 15-SNP, "47-carrier", CFD-0.57 row at chr14:106770868 that nobody actually carries;
  the real observed haplotypes there are ≤2 variants, CFD ≈ 0). Per the per-sample contract — report an
  off-target only when ≥1 real individual carries it — that synthetic representative is no longer
  emitted; the dense region stays visible via the high-variant-density BED + the reference row. **Only**
  `--per-sample` is affected; the population-level default (which *should* report the conservative
  worst case) and sites-only panels are byte-identical. *Expected when diffing a `--per-sample` run
  against 2.7.9:* on dense-window variant sites the reported `highest_CFD` representative — and hence its
  `Start_coordinate` / `CFD_score` / `CFD_ref` and carrier roster — shifts to a **real** carrier
  haplotype (the chimera is gone), so a handful of such rows differ. This is the intended effect, not a
  scoring change: `CFD_alt` and all CFD arithmetic are byte-identical to 2.7.9 (validated on a
  genome-wide run — CFD identical on 189,119/189,132 shared alignments; the differing rows are exactly
  these double-bulge dense-window sites whose chimera representative was replaced by a real-carrier one).

- **Per-cluster representative tie-break → most carriers.** Among off-targets that tie EXACTLY on
  score and severity, the representative shown in `integrated_results` now prefers the haplotype carried
  by the most individuals (applies to the CFD, fewest-mm+b, and CRISPR-Bulge passes); a no-op for the
  unique-best ~99.7% of clusters.

- **CRISPR-Bulge aggregate specificity sanitized.** The CRISPR-Bulge `-1.0` out-of-domain sentinel
  (sites with ≥2 bulges, outside the model's domain) was summed into the aggregate `100/(100+Σ)`,
  driving the CRISPR-Bulge specificity negative; it is now excluded from the sum (no-op for CFD).

- **Indel-derived off-targets now get a `PAM_creation` value (#94, Ann Cirincione).** The field was
  only ever filled on the SNP path, so a PAM created by an insertion/deletion surfaced as `NA` even
  when it was the top-scoring site. The indel analyzer now mirrors the SNP predicate (if any reference
  base in the PAM window is incompatible with the motif, the variant created the PAM; store the ALT
  PAM). Writes the existing `PAM_gen` slot in place (no column shift); skipped when the window holds an
  IUPAC-undefined character (e.g. a bulge `-`). `calc_cfd` untouched.

- **`download --what index` no-ops on a *complete* install but still heals a partial one (#93, Ann
  Cirincione).** Re-running the documented download re-fetched the full tarball (~8.86 GB). It now
  skips the fetch when the install is complete, so a repeat costs no network call — but only when
  complete: a variant index needs its `_INDELS` companion, the shared reference index, and (unless
  `--no-genotypes`) its Tier-1 genotype store. Anything missing falls through to re-fetch just the
  absent piece, preserving the documented "no variant off-targets / Samples degraded → re-run
  download" recovery (and the `--no-genotypes`-then-add-genotypes workflow).

- **No more spurious `BiopythonWarning` at CLI startup.** `dash-bootstrap-components`' sdist drops a
  `pyproject.toml` into `site-packages/`, which Biopython misreads as "importing from a source tree"
  and warns about on every `crisprme.py` invocation. The Docker image already strips that stray file;
  conda/source installs did not, so `crisprme.py --version` printed the warning. Now silenced in two
  places: `crisprme.py` filters that one message before importing Bio (covers any install), and
  `install_from_source.sh` removes the stray file (matching the Dockerfile).

- **Web dropdown options no longer overlap for long labels.** The variant-index dropdown's long entries
  overflowed their fixed row height and collided with the next entry after repeated opens. The
  `variant-dataset` dropdown now reserves room for wrapped labels (`optionHeight`), and a CSS rule lets
  option text wrap and centers it within the row.

- **`targets-scoring` DNA-bulge CFD** now matches CRISPRme's reported CFD convention for in-place
  (Cas-OFFinder / report-style) alignments. The first cut front-trimmed the first `bulge_size`
  columns (a crispritz raw-format assumption), which misaligns an in-place gap that isn't at the
  5' end. It now DELETES the gap column(s) (the looped-out DNA base) from both strands and scores
  20-vs-20, so CFD's position weights stay guide-indexed. Verified against a real CRISPRme report:
  mismatch + RNA-bulge rows reproduce the reported CFD exactly; DNA-bulge CFD is the standard
  bulged-base-excluded value (CRISPRme's internal DNA-bulge gap placement isn't recoverable from an
  in-place alignment, so it stays a documented caveat). Updated `test_dna_bulge_delete_gap`.

- **Web "Load Example" no longer prunes bulged off-targets.** The Load Example button set the
  "Maximum edits" total-edit cap to 4 while loading 4 mm + 1 DNA + 1 RNA bulge, so `--max-total-edits=4`
  silently dropped every 4-mismatch-plus-bulge site (bulges had no headroom at the full mismatch
  budget). The cap is now 6 (= mm + bDNA + bRNA, the recommended default; matches the slider's own
  default and the CLI), and two inconsistent fallback defaults (5, 4) were aligned to 6. +1 regression
  test (`test/web/test_max_edits_default.py`, wired into web-e2e).

- **Web low-memory banner no longer nags a correctly-provisioned host.** A host set to the
  recommended ~64 GB reports a few GB less inside a container (GiB-vs-GB + VM reservation), so the
  banner fired even when Docker was set to 64 GB. Added a detection margin (`_DETECT_MARGIN_GB`), so
  the warning only fires for a clearly under-provisioned host; +1 unit test.

- **Removed the stale "download the offline version" note** from the web form footer. It was a
  hosted-web-service-era leftover — now that the service is retired, a user running the local web
  interface already *is* the full/offline version, so the note only caused confusion.


## [2.7.9] - 2026-10-11

### Added
- **Web low-memory pre-flight guard.** A new-user review found the clickable-Mac path dead-ends: the
  default first Submit is a genome-wide variant-aware search (peaks ~64 GB) that silently OOM-kills
  (exit 137) a typical 16-36 GB laptop. The web form now shows a **pre-Submit warning banner** when the
  host's detectable RAM is below the variant-aware whole-genome threshold (`memory_check.memory_status`,
  threshold `VARIANT_WGS_MIN_GB=64`, honoring `CRISPRME_MIN_GB`/`CRISPRME_SKIP_MEM_CHECK`), pointing to
  the escape hatches (reference-only index, single-chromosome/region, or raise Docker memory). Silent
  when RAM is undetectable; +7 unit tests. (A dedicated exit-137 message on the load page is a planned
  fast-follow; the search log already carries the `warn_low_memory` warning.)
- **`docs/RELEASE_CHECKLIST.md`** — a living release gate: the pre-tag consistency + functional +
  mechanics checks, plus a "regression traps" table that pairs every bug we've shipped (or nearly
  shipped) with the check that catches it. Appended to whenever a release pass finds a new problem.
- **`download --what assembly --sample <id>`** — fetch an HPRC individual (both haplotypes' genome +
  chain + chromAlias into `Assemblies/<id>/`) from the command line — the CLI equivalent of the web
  Data Manager's *Fetch from HPRC*. Closes the last CLI↔web gap; `docs/SETTINGS_DATA_MANAGER.md` now
  carries a full **CLI ↔ web parity** table (every web action maps to a `crisprme.py` command, so a
  CLI-built and a web-built install are interchangeable).
- **Build a variant-aware index from a single user-provided VCF.** `build-index-only --vcf` (and the
  web **Settings → Add a VCF dataset → Build index**) now **auto-splits** a single multi-chromosome
  VCF into the per-chromosome files the enricher (`crispritz add-variants`) requires — so a normal
  user VCF "just works". Previously a single multi-chromosome VCF failed with a cryptic
  empty-chromosome error (`Genomes/<g>/.fa`). (No-op for datasets already named per-chromosome, e.g.
  the shipped indexes.)
- **SNP-only custom VCFs now build a complete index.** A variant dataset with no indels previously
  aborted the whole build at the indel-indexing step (`Indels indexing failed`, empty fake-indel
  contigs); the indels index is now **skipped gracefully** and the SNP variant index is produced
  (SNP+indel co-occurrence simply does not apply to an indel-free dataset).
- **`docs/DATA_LAYOUT.md`** — a clear reference for *where your data lives*: the single user-owned
  data folder (CLI `--path`, Docker `-v …:/DATA`, Apptainer `--bind …:/DATA`), the **shared inputs**
  reused by every search (`Genomes/`, `genome_library/`, `VCFs/`, `Dictionaries/`, `samplesIDs/`,
  `Annotations/`, `PAMs/`, `Assemblies/`, `LiftoverFiles/`) vs. **where each run's outputs go**
  (`Results/<job>/`). Linked from the README quickstart, the Docker quickstart, and the Data-Manager
  guide.

### Changed
- **Final docs polish.** Reworded the web low-memory banner to actionable, web-achievable advice
  (switch to the reference-only index, or raise Docker memory — dropped the CLI-only "single
  chromosome" suggestion that has no web control). Restructured the densest METHODS sections into
  bullets/tables (§1 raw-vs-compressed encoding, §5 population-level comparison, §6 cancer
  annotations, §7 `Observed` column, §8 domain-of-validity + worst-case scoring). Reconciled the disk
  figures to one framing everywhere (~45 GB download → ~85 GB on disk → ~100 GB free; reference-only
  ~25 GB). Standardized the example guide on the full `CTAACAGTTGCTTTTATCAC` (what the web *Load
  Example* button loads). Added an SSH port-forward note to the website Singularity/Apptainer tab for
  reaching the web UI on a headless compute node.
- **CI + test hygiene.** Removed the redundant `docker-image.yml` workflow (single-arch, no-push,
  `checkout@v3` EOL — superseded by `docker-multiarch.yml`); wired the two Dash results-page unit
  tests (`test_results_page_assembly`, `test_results_summary_and_status`) into `web-e2e`; updated the
  `test_complete_test` mock index from `1000G2021` to the shipped default `HGDP1kGP`. The brute-force
  `validate-test` gate (exact set-equality vs an exhaustive aligner, fails the build on any mismatch)
  was audited and confirmed enforced on every PR + push + weekly cron.
- **complete-test docs (§2.2.2).** Download examples now use the default `NRG_3_hg38+hg38_HGDP1kGP`;
  added a note distinguishing the modern no-arg smoke (runs against whichever index you downloaded)
  from the legacy `--vcf_dataset` build-from-raw mode that feeds the `validate-test` gate (1000G only).
- **README/website readability pass (new-user experience).** Applied the docs-review nice-to-haves
  as surgical edits: Quickstart density trimmed (deduplicated the 3× RAM/default-index repeats, index
  pitch collapsed to the comparison table); Highlights five-index run-on → concise lead + table
  pointer; the mode/index decision bullet → a tight 2-column table; the report's `Observed`-column
  cascade and the §6 commercial-licence scenarios → tables; gnomAD-converter "pseudo-individuals"
  de-duplicated; `assembly-search` added to the function list; §1.1 reframed as the stable-2.1.x
  path with the CRISPRme+ update guidance first; Docker GPU wording qualified (CPU is the default,
  GPU optionally accelerates CRISPR-Bulge); `CRISPRITZ_REF` default (v2.9.0) + `http://localhost:8080`
  documented; a few internal-consistency nits (NGG→NRG example label, "three"→"four" commands,
  report list renumbered). No facts/commands/versions changed.

### Fixed
- **Final METHODS + linked-docs review pass (multi-agent, 2 blockers + consistency fixes):**
  - **`--max-total-edits -1`** — METHODS told users to pass `-1` to keep all off-targets, but the
    shipped validator rejects negatives (the search aborts). Dropped the `-1` option and fixed the
    stale in-code comment so doc + comment + validator agree (set it to `mm+bDNA+bRNA`).
  - **Mega-indel allele frequency** — METHODS said mega indels were "not yet frequency-annotated";
    they ARE (per-dataset `AF_<dataset>` + `AF_max` via the `indel_af` sidecar, read by the report).
    Scoped the "SNPs only" statement to the Tier-0 registry.
  - **`download --what vcf` deprecated in docs** — the raw per-dataset VCFs (`vcfs/1000G/`, `vcfs/HGDP/`)
    were never hosted on HF, so the command errored. Removed the misleading examples across README,
    DOCKER_QUICKSTART, the website, the web guide, DATA_LAYOUT and the legacy setup doc; clarified that
    the standard panels ship as prebuilt **indexes** (whose bundled genotype store covers sample-level
    analysis — raw VCFs are not needed) and that `--what vcf` is for custom/self-hosted repos. The CLI
    error now points at `--what index` / `build-inputs/` / `VCFs/<dataset>/`.
  - Consistency/accuracy: METHODS intro names the full default index + composition and the shipped
    version; stale present-tense "2.5.3 ships raw" / chrX "forthcoming" anchors reframed/resolved; a
    registry-cache speedup number reconciled to the source code (326→~89 s, 3.66×); the legacy-setup
    CRISPRitz-version self-contradiction collapsed to `v2.9.0`; three stale `INPUT_FORMATS` code line
    citations corrected; `PRECOMPUTED_INDEXES` `<vcf>` token defined once; `CRISPRME_IUPAC_CAP` default
    (10) stated. Also fixed a README download example that repeated `HGDP1kGP` under a "1000G-only" label.
- **Docs/website review pass (multi-agent section-by-section review, 3 blockers closed):**
  - README default-index per-source split said `HGDP (929) + 1000 Genomes (3162)` — contradicted the
    correct `925 HGDP + 3,166 1000 Genomes = 4,091` elsewhere in the same file; corrected.
  - README report-Summary example cited `3,477 individuals for 1000G+HGDP` (the retired-hybrid
    panel size) — corrected to `4,091` for `NRG_3_hg38+hg38_HGDP1kGP`.
  - Website Conda/Mamba path told pre-2.2.0 stock-Bioconda users to run CRISPRme+-only subcommands
    (`download`, `web-interface`) the stock package lacks — now routes them to the legacy `setup`
    and points the fast download/web path at the CRISPRme+ Docker/source install.
  - Also: §2.1 directory list was missing `genome_library` / `Dictionaries` / `Assemblies` and the
    one-working-folder framing (added, links DATA_LAYOUT.md); `sampleIDs` → `samplesIDs`; website
    hero now names the shipped default; the first-launch `~45 GB` figure is reconciled with the
    `~100 GB` disk budget; version-specific "unreleased 2.7.8 / in preparation" prose made
    version-agnostic; "dict-less" download jargon relabelled "variant-aware".
- **Web default variant panel now honours the re-phased default.** The first-paint variant-dataset
  seed (`_preferred_variant`) was called without the genome, so its genotyped-**phased** preference +
  sample-count tiebreak were skipped — with two or more phased panels installed it could seed a
  non-default panel. Both call sites now pass the genome, so the default page consistently proposes
  the SHAPEIT5 re-phased `NRG_3_hg38+hg38_HGDP1kGP` as the recommended variant default (still fully
  name-free: the preference is read from each index's `data_type` manifest).
- **No surface advertises a retired index.** Swept the repo for indexes removed from HuggingFace in
  v2.7.8 and repointed the few remaining references at the live catalog: the `seq_script/merge_panels/`
  README (retirement banner + repoint to `HGDP1kGP`), the `onekg2021_build.sh` header (reworded from
  "the default index" to an *alternative* single-source panel), a `pages_utils` docstring example, and
  the `test_variant_dropdown` docstring (clarifies the two-source `1000G_HGDP` fixture is a generic
  discovery-mechanism stand-in, not a shipped index). Archived 2.5.x docs already carry retirement
  banners and are unlinked from the live site.
- **Web Settings / Data-Manager (3 fresh-user-QA findings):**
  - Clicking **Download index** on an already-installed index re-downloaded all its GB and blocked
    the single-slot job queue; it now short-circuits with *"Index '…' is already installed — nothing
    to download."*
  - An in-progress download's `.stage_<genome>` staging dir was listed as an **installed genome** (and
    offered in the build / search / delete dropdowns); dot-dirs (staging + assembly markers) are now
    excluded from the installed-genome listing.
  - Launching a **Download / Build** left the inline feedback blank (job status appeared only in the
    Activity panel); every job launch now confirms *"Started — progress is shown in the Activity
    panel."*
- **Web-submitted `assembly-search` was broken** (`ModuleNotFoundError: No module named
  'validate_inputs'` at startup, so every personal-assembly search failed immediately). Two causes,
  both fixed: (1) crisprme.py's install-path correction hard-stripped a 3-char `"bin"` suffix, so when
  the web spawned its `opt/` copy (`<prefix>/opt/crisprme/crisprme.py`) the PostProcess path was
  garbled — it now detects whether PostProcess is a direct sibling (opt/ copy or source checkout) or
  reached via `opt/` (bin copy); (2) the job was launched with `--debug`, whose cwd-relative
  PostProcess path also missed (the job's cwd is the Results output dir) — `--debug` now only switches
  to that path when it exists, and the web assembly-search command no longer passes `--debug`. Verified
  live on a real HPRC individual (both haplotypes search + `--gene_annotation` closest-gene wired).
- **`assembly-search` (and `complete-search`) aborted on a read-only install** (Apptainer/Singularity
  SIF) with `truncate: … vuoto.txt: Read-only file system` (issue #143): the results-integration step
  stripped a trailing newline from the "no empirical data" placeholder, which is the shipped read-only
  `PostProcess/vuoto.txt`. It now only truncates a real, non-empty, writable file. (Docker's writable
  layer masked this; it affected HPC SIF runs.)
- **Web-submitted `assembly-search` crashed in the combine step** with `shutil.SameFileError`: the web
  writes the guide straight into `Results/<job>_combined/.guides.txt`, then `write_combined_guides_file`
  copied the guide onto that same path. It is now a no-op when source and destination are the same
  file. With this, a web assembly-search runs **end-to-end** — both haplotype searches → hg38
  reconciliation → the combined report with per-haplotype CFD + closest-gene columns (verified live on
  HPRC HG01255: 60,745 off-targets, `Annotation_closest_gene_*` present).
- **Docs/consistency precision pass (full release-gate QA, 161 PASS / 14 WARN / 2 FAIL).** Corrected
  the HGDP+1kGP cohort split to **925 HGDP + 3,166 1000 Genomes** (the shipped BCF header-derived
  split; still 4,091) across README / METHODS / DOCKER_QUICKSTART / PRECOMPUTED_INDEXES;
  `gnomAD-converter --help` now lists **v3.1, v4.0, and v4.1 (incl. joint VCFs)** (it already
  supported v4.1); documented the `scorer-env list` action; fixed the Dockerfile CRISPRitz comment
  (→ v2.9.0), the README `download --what` narrative (added `assembly`), the DESIGN_mega "two
  predefined indexes" framing (now the published set), the TensorFlow "2.13.1" → "2.13.x per-arch"
  wording (Apple-Silicon is 2.13.0), and drift-prone code-line citations in INPUT_FORMATS.
- **`complete-test` / `setup` help clarified.** `complete-test`'s "no prebuilt index" pointer now
  recommends the default `NRG_3_hg38+hg38_HGDP1kGP` (was `1000G2021`); the `--vcf_dataset`
  (1000G | HGDP | 1000G+HGDP) help now states it is the **legacy build-from-raw-VCF test panel**
  (1000 Genomes 2019 + HGDP 2019), explicitly **not** the shipped re-phased HGDP1kGP default and
  **not** the retired `NRG_3_hg38+hg38_1000G2021_HGDP` index. `setup --help` now points to the
  faster modern `download --what all` path (setup is the legacy from-scratch FTP download).

## [2.7.8] - 2026-10-11

### Added
- **Build a new-PAM index for a published dataset.** The PAM-independent enriched-genome "kits"
  for the re-phased `NRG_3_hg38+hg38_HGDP1kGP` and sites-only `NRG_3_hg38+hg38_mega` datasets are
  now published on HuggingFace (`build-inputs/hg38_HGDP1kGP.tar.gz`, `build-inputs/hg38_mega.tar.gz`,
  each with `SHA256SUMS`). A new `docs/PRECOMPUTED_INDEXES.md` section documents downloading a kit
  and indexing **any** nuclease/PAM (NGG, NNGRRT, TTTN, …) off it, plus the full source-to-kit
  reproduction (SHAPEIT5 re-phasing + data provenance for HGDP+1kGP; the five-source merge + MAF
  filters for mega). `METHODS.md` gains a re-phasing-provenance note and a "Re-indexing for a
  different PAM" subsection; `README.md` and the data-setup guide cross-link the new section.

### Fixed
- **Web `assembly-search` could not be submitted.** The hidden genome/chain/chromAlias holders
  auto-populated from the Individual picker were `dcc.Dropdown`s, which silently drop a value that
  is not one of their options; the picker stores cwd-relative *paths*, so the submit handler read
  `None` for all six and always reported "missing fields". They are now `dcc.Store` components
  (hold arbitrary strings), so a web-submitted assembly-search launches correctly.
- **Web `assembly-search` did not add closest-gene columns.** The submit handler discarded the
  gencode companion returned by `build_active_annotation`; it now passes `--gene_annotation`
  (the bundled `gencode.protein_coding.bed`) when the built-in annotation bundle is enabled, so a
  web-submitted job gets the `Annotation_closest_gene_*` columns (parity with complete-search).
- **`synth_sites_gt.py` wrote plain gzip instead of BGZF**, so `tabix` rejected the output
  ("not BGZF") and the documented sites-only (mega) fake-indel reproduction recipe failed. It now
  writes BGZF via pysam (with a BGZF-magic-byte test assertion).
- **`seq_script/merge_panels/mega_build_indels.sh` never placed the fake-indel genome** into the
  index directory — its `strip_and_place` glob (`*fakechr<N>*`) did not match the enricher's
  `fake_hg38_mega_<chr>` directory name. Search was unaffected (it uses the index bins), but the
  PAM-independent rebuild genome was missing; the glob is fixed.
- **Migration-guide license row was misleading.** The "What changed vs stock CRISPRme" table framed
  CRISPRme 2.1.14 as merely "AGPL-3.0 (copyleft)", implying AGPL alone permitted commercial use.
  Stock CRISPRme was dual-licensed — AGPL for academic/non-commercial use **plus** a separate
  commercial license for commercial use. The row now states that both CRISPRme and CRISPRme+ require
  a separate commercial license for commercial use; only the academic-use license changed
  (AGPL-3.0 → MGBOA 1.0).

### Changed
- **Documentation + website consistency sweep.** Version strings were unified to `2.7.8` across
  `README.md`, the website (`docs/index.html`), `docs/DOCKER_QUICKSTART.md`, the web-interface
  user guide, `docs/PRECOMPUTED_INDEXES.md`, and `install_from_source.sh` (several surfaces had
  drifted to `2.6.x` / `2.7.1` / `2.5.5`). The legacy data-setup guide now points to the modern
  `crisprme.py download` flow for first-time setup.
- **Fresh-user consistency pass.** A full install→run→build→interpret walkthrough surfaced and
  fixed: the **default index** is now consistently **HGDP + 1000 Genomes** across README, the
  website, the Docker quickstart, and the web-interface guide (several spots still named the old
  1000G-2021 default); the website RAM figure is corrected to **64 GB** for a genome-wide
  variant-aware search and now surfaces the **one-line installer**; a CLI-guide example that
  dropped the PAM `N`-padding (and would prune all off-targets) is fixed; the web guide gains an
  **"Understanding your results"** reference (CONFIRMED vs PUTATIVE, carriers, key columns); and
  a `docs/FUTURE_WORK.md` captures deferred enhancements.
- **One-click installer moved into this repo.** `install.sh` / `install.ps1` (previously served
  from the legacy `pinellolab/CRISPRme` repo) now live in `docs/` here and are served at
  `https://pinellolab.github.io/crisprme-plus/install.{sh,ps1}`, so the release owns its own
  installer. Their default first-run download is switched from the old `1000G-2021` index to the
  recommended **HGDP + 1000 Genomes** default, and the stated size corrected to **~45 GB** (the old
  "~75 GB" was wrong). The one-liner URLs in the README, website, and `install/README.md` are
  updated to match. (The old URL should be left as a redirect for existing bookmarks.)

### Removed
- **Retired ~71 GB of stale/superseded precomputed indexes from HuggingFace.** Deleted the
  superseded hybrid `NRG_3_hg38+hg38_1000G2021_HGDP` (+ its genotype companion), which is replaced
  by the fully re-phased `HGDP1kGP` default; the orphaned v2.3.0 dict-less lineage
  (`NRG_3_hg38-dictless+hg38_1000G_HGDP`, `NGG_3_hg38-dictless+hg38_1000G_HGDP`,
  `genotypes_hg38_1000G_HGDP`); and the unused reference-only `NGG_3_hg38`. The hosted catalog is
  now the four production indexes (`HGDP1kGP` default, `1000G2021`, `HPRC`, `mega`) plus
  reference-only `NRG_3_hg38`; all user-facing docs were scrubbed to match (catalog entries,
  download commands, and every worked example repointed to a hosted index).

## [2.7.7] - 2026-10-10

### Added
- **Closest-gene annotation for `assembly-search`** (`--gene_annotation`, #66). A
  nearest-feature (BEDOPS `closest-features`) lookup adds the closest gene + signed
  distance to every hg38-mapped off-target of a personal diploid assembly — `Gene` +
  `Gene_distance_kb` in the curated report tables / web result page, and
  `Annotation_closest_gene_name` / `_ID` / `_distance_(kb)` in the full TSV
  (distance `0.0` = overlapping, negative = the other side; haplotype-non-mappable
  sites have no hg38 coordinate and so get no closest gene). Validated end-to-end on a
  real diploid assembly (HG01255 chr19 → 952/960 sites annotated) and in the web UI.
- **Variant-dataset retrieval recipes** under `paper/reproducibility/variant-datasets/`
  for 1000G 2019/2021, HGDP, gnomAD v4.1, TOPMed and All-of-Us (paper reproducibility,
  docs-only; #45).

### Changed
- Docs: README (`--gene_annotation` nearest-feature columns + assembly-search support +
  variant-datasets pointer) and the web-interface user guide (assembly result columns).

## [2.7.6] - 2026-10-09

Stability release candidate. One correctness hardening on top of v2.7.5; no change
to the search engine, default index, or Docker/Bioconda toolchain.

### Changed
- **`--samplesID` over-listing is now a hard ERROR (was a warning).** A `--samplesID`
  that lists samples genotyped in *none* of the provided VCFs silently inflates the
  panel AN (phantom samples are counted as hom-ref) and deflates every reported
  allele frequency (Samples / AF / MAF) — no crash, just wrong numbers (#46). Since
  there is no legitimate reason to list a sample absent from every VCF, pre-flight
  validation now refuses to run and points to the fix (a VCF-filtered samplesID, or
  the `registry_fix_an` / genotyped-panel transform). The shipped default indices
  (built with correct panels) and index-path searches are unaffected — this only
  guards fresh `--genome --vcf --samplesID` builds with a mis-listed panel.

### Fixed
- **Default 1000G samplesID over-listed its VCF panel.** The shipped
  `samplesIDs.1000G.txt` listed 3500 samples while the complete-test 1000G VCF
  (`ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019`) genotypes only 2548 —
  the 952 phantom samples were counted as hom-ref, deflating every reported AF
  ~1.37× (#46), and (with the hard ERROR above) blocked the default 1000G
  `complete-test`. The panel is now filtered to exactly the 2548 VCF-genotyped
  samples (HuggingFace data repo + in-repo fallback + `MD5SAMPLES` pin updated).
  HGDP was verified already correct (929 ↔ 929).

## [2.7.5] - 2026-10-09

Stability release: off-target scoring correctness (CFD audit), assembly-search
coordinate + report fixes, and test-suite hardening. No change to the search
engine, the default index, or the Docker/Bioconda toolchain.

### Fixed
- **CFD scorer — INDEL-path N-in-PAM divergence.** `analisi_indels_NNN.calc_cfd`
  had drifted from the canonical SNP-path `new_simple_analysis.calc_cfd`: an `N`
  in the scored 2 bp PAM kept a non-zero CFD on the INDEL path, whereas the SNP
  path zeroes a non-canonical PAM (`pam_scores.get(pam, 0.0)`, issue-#94 guard);
  it also carried a dead `if "N" == sl` branch. The INDEL twin is now byte-for-byte
  equivalent to the SNP path (an `N` genomic base is unknown → zeroing is
  consistent and conservative), pinned by a new regression test
  (`test_calc_cfd_twins_agree.py`). A full CFD correctness audit confirming the
  core is bit-identical to the Doench-2016/CRISPOR reference is documented in
  `docs/analyses/cfd_correctness_audit.md`. (#63)
- **assembly-search — hg38 off-target coordinates were off by one and lost
  strand.** Off-targets are now lifted via both end bases as stranded records,
  with orientation resolved and non-mappable sites refused rather than
  mis-placed; two edge-case crashes (contig-edge `impg`, empty lift) fixed. (#62)
- **assembly-search report — stale curated-output flags + inconsistent zip
  schema.** The module-level curation flags (`_DROP_MAF`, `_PRESENT_ANN_KINDS`,
  `_HAS_VARIANTS`, `_DROP_KINDS`) are now set on entry to *both* report builders,
  so an assembly report rendered after a complete-search can no longer inherit
  stale flags; and every table in an export zip now shares one schema (decided
  once from the pooled frame). Complete-search report output is unchanged
  (verified byte-identical). (#64)
- **Test suite — collection-order-dependent failures.** `test_bulge_cap.py` no
  longer leaks its import-time `app`/`dash`/library stubs into `sys.modules`, so a
  later-collected test's `from app import …` resolves the real module regardless
  of collection order (fixes two order-dependent `TestAnnotationLogNote` failures).

### Changed
- **assembly-search report columns.** The combined annotation column is split
  into per-annotation columns matching the complete-search report, and the new
  haplotype-context columns (`Haplotype_origin`, `hg38_orientation`,
  `hg38_lift_confidence`, `n_copies`/`copy_loci`, `hg38_end`) are surfaced;
  assembly-irrelevant (e.g. VCF-specific) columns are dropped. (#64)

## [2.7.4] - 2026-10-08

### Changed
- **Pinned CRISPRitz to v2.9.0** (`Dockerfile` + `install_from_source.sh`). CRISPRitz
  v2.9.0 is now a **pure enumeration engine** — all scoring, annotation and reporting
  were removed from CRISPRitz (they live in CRISPRme+), which drops its azimuth
  `scikit-learn==1.1.3 / numpy==1.24.4 / pandas==2.0.3 / scipy==1.10.1` pins. This has
  **no functional effect on CRISPRme+** (which only uses CRISPRitz's `index-genome` /
  `search` / `add-variants` engine — verified byte-identical, golden-search regression
  on x86_64 + arm64) and unblocks publishing CRISPRme+ on **Bioconda** (the `crisprme`
  package can now depend on `crispritz` without the old, unsolvable ML version pins).

## [2.7.3] - 2026-10-08

### Changed
- **Pinned CRISPRitz to v2.8.4** (`Dockerfile` + `install_from_source.sh`), which carries the
  CRISPRitz #44 enricher fix: on **multiallelic** records the `add-variants` enricher previously
  matched a sample to an ALT allele by substring-searching the raw genotype text and stopping at
  the first hit, so (1) a record with ≥10 ALTs could bind a sample to an allele it does not carry
  (`0|12` matched allele `1`) and (2) a sample carrying two different ALTs (`2|1`) had its second
  allele dropped. The genotype is now parsed into integer alleles and the sample is recorded under
  every ALT it carries. CRISPRme+'s shipped indices are `bcftools norm -m -any` pre-split to
  biallelic (unaffected); this corrects per-sample carrier assignment for **user-supplied
  multiallelic VCFs**. The biallelic path and the enriched FASTA are unchanged.
- **The CRISPR-Bulge scorer is now a guaranteed part of a source install, not best-effort.**
  `install_from_source.sh` builds the `cbulge` env **and compute-self-tests it** (`scorer-env
  create && scorer-env check`), and **aborts the install** if either fails — mirroring the Docker
  image (`build_scorer_envs=1`, failure fatal). Opt out deliberately with
  `CRISPRME_SKIP_SCORER_ENV=1`.

### Fixed
- **A missing/broken CRISPR-Bulge scorer env no longer silently degrades a search to CFD-only.**
  `complete-search` now **fails fast up front** (before the long search) with the one command that
  fixes it when the scorer env is not ready, instead of discovering it per-chromosome in
  post-analysis. A deliberate CFD-only run is still possible with `CRISPRME_SKIP_SCORER_ENV=1`,
  which proceeds with a single loud notice. The scorer-unavailable banner is written to **stdout,
  not stderr** (the post-analysis pipeline treats any stderr byte as fatal, so the old banner
  turned a deliberate CFD-only run into a failed run — supersedes #59). +1 regression test.

## [2.7.2] - 2026-10-08

### Fixed
- **#46 (co-occurrence path): Tier-1 genotype axis was not filtered to VCF-genotyped samples.**
  The phantom-sample filter (`genotyped_samples`) was wired on the Tier-0 registry
  (`compile_from_dict`) but not on the Tier-1 genotype store (`compile_genotypes_from_dict`), so an
  over-listing samplesID inflated the Tier-1 sample axis / AN and **deflated the per-sample
  CONFIRMED-cis joint-AF denominator**. The same `genotyped_samples` set is now threaded through to
  `tier0_compile.build_sample_meta` (already filter-capable); no-op when `None` (batteries install /
  source VCF absent). Build-path only — correctly-built shipped indices are unaffected (e.g.
  HGDP1kGP's header-derived 4,091-sample panel has no phantoms). Added
  `test_genotyped_samples_filter_drops_phantom_from_axis`.

## [2.7.1] - 2026-10-07

### Fixed
- **Report: `IntOGen_cancer_driver` column rendered `-` in every row.** `_curated_cell()` had no
  `intogen` branch, so the value fell through to the trailing `else: v = None` and displayed as `-`
  for every off-target. Added the missing `elif kind == "intogen"` branch (regenerating the curated
  top-1000 goes from 0/1000 to 45/1000 populated IntOGen cells; spot-checked on BRCA2 / EPHA3 /
  PTPRK coding-region off-targets). Added a guard that every `kind` declared in `CURATED_COLUMNS` is
  matched by a branch in `_curated_cell`. (#58, @anncir1)
- **CLI: `generate-report --no-maf` was silently ignored.** The documented top-level
  `crisprme.py generate-report` wrapper hand-parsed only its four value-flags, so the boolean
  `--no-maf` was dropped with no error and the MAF column was still emitted. It is now parsed
  (`"--no-maf" in args`) and threaded into `build_report(drop_maf=...)`, listed in the help, and
  covered by a test asserting the MAF column is actually removed.
- **Web: per-cluster view/download silently dropped all 24 CRISPR-Bulge columns.**
  `change_headers_bestMerge.py` reordered the 3-scorer `.bestMerge.txt` through a fixed `new_order`
  list that predates CRISPR-Bulge and contains no `CRISPR_BULGE_*` names, so the pandas column
  selection silently discarded the entire CRISPR-Bulge block (no crash — all listed names were
  present) from the genomic-region cluster download. The block is now preserved (no-op on a
  CFD-only input); new `test_change_headers_bestmerge.py` locks it in.
- **Web: the Reset button never cleared the threshold dropdown.** The reset callback's Output
  targeted the prop `"value "` (trailing space) instead of `"value"`, so Dash silently never wrote
  it. Fixed, plus `test_dash_output_props.py` guards every `pages/` Output/Input/State prop against
  stray-whitespace / empty names (the same silent-inert class as the IntOGen column).

### Added
- Coverage tests for the "declared-but-dead" bug class (an output field/flag that is declared but
  has no populating/wiring code, silently rendering a placeholder/no-op in every case): the
  CURATED_COLUMNS↔`_curated_cell` guard (#58), the `--no-maf` drop assertion, the CRISPR-Bulge
  per-cluster preservation test, and the Dash callback-prop whitespace guard.

## [2.7.0] - 2026-10-07

### Added
- **Scorer-env build is registry-driven + compute-verified (robust release).** The Docker image
  now provisions **and COMPUTE-self-tests every env in the `scorer_env.SCORER_ENVS` registry**
  (via `scorer_env.build_all`) instead of hardcoding `cbulge` — the modular scorer registry is the
  single source of truth, so adding a scorer env automatically builds it into the image. The build
  runs a real compute self-test (`scorer_env.selftest`: scores a perfect-match vs a mismatched
  target and asserts real, in-`[0,1]`, non-degenerate scores) rather than an import-only check, so
  a broken / miscomputing / weight-less scorer **fails the image build** instead of silently
  shipping (catches the tensorflow-metal GRU-miscompute class). `crisprme.py scorer-env
  check`/`doctor` now run the same compute self-test.
- **New recommended default variant index: `NRG_3_hg38+hg38_HGDP1kGP`** — the gnomAD HGDP + 1000
  Genomes callset (4,091 samples = 929 HGDP + 3,162 1000 Genomes), jointly **SHAPEIT5-re-phased** so
  **both** cohorts are phased: HGDP off-targets now get **CONFIRMED cis** + named per-sample carriers
  (not PUTATIVE-from-phasing), covering HGDP's seven genetic regions. Published to HuggingFace
  (`indexes/NRG_3_hg38+hg38_HGDP1kGP.tar.gz` + `genotypes_hg38_HGDP1kGP.tar.gz`); SNP+indel
  searchable; supersedes the hybrid `NRG_3_hg38+hg38_1000G2021_HGDP`.
- **PAR-aware chrX ploidy.** chrX allele frequencies now use the correct ploidy per region — diploid
  in the pseudoautosomal regions (PAR1/PAR2, AN=8182 for a 4,091-sample panel) and haploid-male in
  the non-PAR region (AN=5990) — in both the registry build and the search-time k≥2 co-occurrence
  denominators. Fixes a ~1.37× PAR allele-frequency inflation; autosomes/chrY unchanged.

### Changed
- **A missing/broken ML scorer env is now LOUD.** A search that degrades to CFD-only because the
  CRISPR-Bulge env is absent/broken prints an un-missable banner to **stdout + stderr** (was a
  one-line stderr note buried in `log_error`) — so a CFD-only run is never silent.
- **Default variant index flipped to `NRG_3_hg38+hg38_HGDP1kGP`** (was `NRG_3_hg38+hg38_1000G2021`).
  The web UI picks it automatically (richest genotyped-phased panel, by sample count — no hardcoded
  name); CLI help + docs recommend it first. `1000G2021` remains the 1000-Genomes-only alternative;
  `1000G2021_HGDP`, `HPRC`, and `mega` remain available.

## [2.6.2] - 2026-09-28

### Added
- **`assembly-search`: direct haplotype-vs-haplotype reconciliation (impg / minimap2).** The two
  personal haplotypes are now reconciled directly against each other (cached, threaded pairwise
  alignments), independent of `liftOver` — more accurate two-haplotype off-target reconciliation.
  `minimap2` / `impg` are checked at run start (`check_impg_available()`). (#53)
- **`assembly-search`: hg38 annotation of reconciled sites (`--annotation`).** Reconciled
  off-target sites can be annotated against the hg38 functional / gene tracks; a failed or missing
  annotation degrades gracefully and never discards an otherwise-finished two-haplotype search. (#55)

### Fixed
- **Non-human genome robustness.** Genome-layout detection and empty-result handling fixes
  surfaced while running CRISPRme on a non-human (pig) genome. (#56)
- **Restored the brute-force benchmark CI gate (`validate-benchmarks`).** The v2.6.0
  `complete-test` rewrite made `run_crisprme_test` always require a prebuilt index and run a
  single example-guide smoke, which silently dropped the CI's download + per-benchmark
  on-demand-build flow — so `validate-test` had no predictions to compare against the committed
  brute-force ground truth and the gate failed. `run_crisprme_test` now branches: the default
  (user) path keeps the no-auto-build prebuilt-index smoke, while the CI path (when
  `CRISPRME_ALLOW_ONDEMAND_BUILD` is set, as the workflow does) downloads the test data and runs
  every registered benchmark with on-demand index build, producing the per-benchmark output dirs
  `validate-test` needs. The brute-force comparison against CRISPRme's predicted off-targets is
  exercised again.
- **Guardrails so this class of regression can't recur silently.** Added `test_complete_test.py`
  — a fast, hermetic dispatch test (in the push-to-main unit suite) that pins the two-mode
  contract: CI mode (`CRISPRME_ALLOW_ONDEMAND_BUILD` set) downloads + builds each registered
  benchmark on demand with no `--index-path`, and user mode requires a prebuilt index and never
  downloads/builds. It fails against the broken rewrite. Also made `validate-benchmarks` (the
  brute-force gate) run on **direct pushes to `main`** touching the pipeline — not just PRs +
  the weekly cron — so a fast-forward release can no longer bypass it (the gap that let the
  breakage sit unnoticed since mid-September).

## [2.6.1] - 2026-09-28

### Added
- **The default image is now GPU-capable — one image, both modes.** `pinellolab/crisprme:latest`
  (and `:<tag>`) builds its **amd64** layer with the conda-forge CUDA TensorFlow
  (`tensorflow=2.13=cuda*`, validated correct + fast on an NVIDIA A100), so the CRISPR-Bulge scorer
  runs on the GPU under `docker run --gpus all …` and **falls back to CPU transparently** when no
  GPU is visible (the compute-backend device guard; byte-identical results) — no flag needed for
  CPU. The **arm64** layer stays CPU (CUDA has no ARM build), so Apple Silicon is unaffected. A
  single `docker pull pinellolab/crisprme:latest` therefore works everywhere and uses the GPU when
  present; the only cost is a larger amd64 image (bundles cudatoolkit/cudnn). Build the Dockerfile
  with `--build-arg scorer_backend=cpu` for a lean CPU-only image if size matters. Selection is via
  the Dockerfile `scorer_backend=auto` default keyed on `TARGETARCH`.
- **`Gene_region` column — exon/intron/UTR granularity for the gene annotation, on every
  report surface.** States in one word where an off-target sits relative to the nearest
  protein-coding gene: `CDS` (coding exon), `5'UTR`, `3'UTR`, `exon` (non-coding-transcript
  exon), `intron` (inside a gene body but not an exon), or `intergenic`. Computed from the
  existing `Annotation_GENCODE` feature-set (no new pipeline pass) and kept coherent with the
  `Gene` / `Gene_distance_kb` columns — `intergenic` is pinned to `Gene_distance_kb > 0`, so
  the region never contradicts the distance. Surfaced **consistently everywhere** from ONE
  shared helper (`utils.gene_region_class`): the raw `integrated_results.tsv`
  (`Annotation_gene_region`, written by the integrator), the in-report curated table, and
  every download TSV (all tiers, panel, top1000, variant_created); documented in the report's
  annotation legend. The raw `GENCODE` column still keeps the full overlapping feature-set.
  Report curation also derives it on the fly, so it renders on pre-existing
  `integrated_results.tsv` files too.

### Fixed
- **GPU image now actually builds its CUDA scorer env (and a broken scorer env can no longer
  ship silently).** The `cbulge` CUDA solve failed on GPU-less builders (e.g. GitHub CI) with
  `__cuda missing`, because the micromamba base activation exports `CONDA_OVERRIDE_CUDA=""` and
  `scorer_env` used `setdefault` (which will not replace an existing empty value). Now the
  override is force-set to `11.8` when empty/absent, so the CUDA TensorFlow build resolves on any
  builder (the image still falls back to CPU at runtime when no GPU is present). Additionally, the
  Dockerfile scorer-env build step is now **FATAL** — a failed or incomplete `cbulge` env fails
  the image build (verified by importing TensorFlow) instead of being swallowed by a warning and
  shipping an image with no scorer.

## [2.6.0] - 2026-09-28

### Changed
- **New default search: 4 mismatches + 1 DNA + 1 RNA bulge (6-edit budget).** The web form
  and CLI now default to `--mm 4 --bDNA 1 --bRNA 1` with `--max-total-edits 6` (was a 6/2/2
  ceiling with a 4-edit budget). This keeps the default in the CRISPR-Bulge scorer's validated
  **single-bulge** domain and, crucially, sizes the total-edit budget to the params so a bulged
  off-target at the full mismatch budget is no longer silently pruned. Simple mode (Advanced
  panel closed) fixes the per-type bulge cap at 1; the CLI likewise defaults omitted
  `--bDNA/--bRNA` to a single bulge of each type. Open the Advanced panel / pass explicit
  `--bDNA/--bRNA` (and raise `--max-total-edits` to their sum) for deeper searches.
- **Per-sample availability + label are index-aware on the web.** The "Per-sample" analysis
  option is auto-enabled only for genotyped panels (grayed out + reverted for sites-only like
  `mega`), and its label now states what it buys on the chosen index: **CONFIRMED cis + named
  carriers on a phased panel**, **carriers with PUTATIVE cis on an unphased panel**, or the
  hybrid mix.
- **CRISPR-Bulge is the machine-learning off-target scorer.**
  The legacy vendored RandomForest (scikit-learn) ML scorer is retired in favor of CRISPR-Bulge
  (Yaish & Orenstein, *NAR* 2024; TensorFlow GRU ensemble; MIT), which is more accurate
  — ~2.1× overall and ~5.4× on bulge-containing off-targets by AUPR on Refined-TrueOT —
  and faster per off-target on CPU. **CFD remains the primary score** (fast, in-process,
  pure-Python); CRISPR-Bulge is the secondary ML score. To keep the main environment free
  of a heavy TensorFlow pin, the scorer runs in its **own dedicated conda env** (`cbulge`),
  invoked over a persistent-worker batch protocol; if that env is absent the run completes
  on CFD with a single warning (the ML column is `-1`). Reports and the web UI now label
  the column/plots/legend "CRISPR-Bulge" and calibrate on its own [0,1] scale
  (0.5 / 0.2 / 0.1 bands); the physical `CRISPR_BULGE_score_*` column name and `.bestCRISPR_BULGE`
  file are retained as stable internal identifiers so older reports still render.
  The ensemble is a single-bulge model, so off-targets whose alignment needs ≥2 bulges (or a
  ≥2-bp bulge) are NOT ML-scored — they are nulled to `-1` and carried by CFD (the primary
  score) + mismatch/bulge counts. (An earlier build reduced such alignments to a single bulge;
  an adversarial review showed that reduction could corrupt the alignment and, on a non-monotonic
  model, was not provably conservative, so it was removed in favor of the honest null. Each
  off-target locus is still ML-scored on its best ≤1-bulge alignment when one exists.)
- **Modernized the main environment now that the legacy ML scorer's hard pins are gone.**
  `scikit-learn` is removed entirely (nothing in the main env imported it after the legacy
  RandomForest scorer was retired);
  `numpy` 1.24→≥1.26, `scipy` 1.10→≥1.11, `pandas` 2.0→≥2.1, and the `matplotlib-base` ceiling
  is dropped. `numpy` is capped `<2` and `pandas` `<3` as deliberate guards (the pysam /
  CRISPRitz C-ABI, and pandas 3.0 copy-on-write) — both are validated fast-follows. The
  full unit suite passes on the rebuilt, un-pinned environment (783 tests on the
  fresh-from-`environment.yml` source install).
- **The CRISPR-Bulge scorer env is architecture-aware, with identical scores on x86-64 and
  arm64.** conda-forge ships `tensorflow-cpu=2.13` only for x86-64 (aarch64 has just 2.18/2.19),
  so the `cbulge` env is now built per-arch behind the same name: conda `tensorflow-cpu=2.13` on
  x86-64, the conda CUDA build on GPU hosts, and — new — the **same TensorFlow 2.13.1** from the
  official PyPI aarch64 wheel on Linux ARM (base deps from conda, TF from pip, mirroring the
  Apple-Silicon Metal path). Same version + weights → validated **identical**: on a 254-pair panel
  (150 with bulges) x86-64 vs aarch64 scores agree to max |Δ| = 3.6e-7 with **zero** differences at
  display precision and **zero** threshold-band flips. The multi-arch Docker image therefore ships
  the full scorer on both arches (previously arm64 would have degraded to CFD-only). The scorer-env
  solve also honors the same `CONDA_CHANNEL_BASE` mirror as the main env (e.g. `https://prefix.dev`),
  so `scorer-env create` works on networks that block `conda.anaconda.org`.
- **Alternative-alignments output is now mode-driven (off by default in the
  population-level analysis).** The `..._all_results_with_alternative_alignments.tsv`
  dump — the *non-best* alignments per locus — grows combinatorially with the edit
  budget and its annotation/sort/integration was the single most expensive
  post-analysis step on a large search, yet the report, summary tables, mismatch/bulge
  matrix and top-100 panel are all built from the *best* alignment per locus and never
  read it. It is now emitted only under `--per-sample`; the default population-level
  run drops the non-best rows right after the merge, skipping the expensive step. New
  `--alt-alignments` / `--no-alt-alignments` flags override either way.
  `assembly-search` no longer forces it on either (its haplotype reconciliation reads
  only `*_integrated_results.tsv`), so its per-haplotype searches run lean too. (A worst-case
  6mm/2+2/max-8 search on the 5-source mega had ballooned this file past 160 GB and
  made the run take days; the default population path no longer pays that cost while
  the report is byte-identical.)
- **License: CRISPRme+ is now the MGB Open Access License 1.0 (MGBOA 1.0).** The
  software moves from AGPL-3.0 to MGBOA 1.0 (non-commercial, non-revenue-generating
  academic use; commercial use requires a license). `LICENSE` carries the full MGBOA
  text; the README, GitHub Pages footer, and the generated-report footer are updated
  to match (the report footer uses the MGB-approved "License and permitted use" +
  disclaimer language). The main `pinellolab/CRISPRme` repo is relicensed to match.
- **Report: the off-target Mismatch/Bulge matrix is now resolved by bulge TYPE
  (DNA vs RNA).** The single matrix splits each row into DNA-bulge and RNA-bulge
  counts (derived from the guide-aligned gap positions), so off-targets are countable
  by bulge type; the coarse total-bulge-only matrix is removed (the DNA/RNA table
  includes the 0-bulge row, so it is a strict superset and keeps the perfect-match
  highlight).
- **Report: variant identifiers are shown as `chrom;pos;ref;alt`** (with the rsID as a
  companion), instead of preferring the rsID — normalizing the previously mixed
  rsID / `pos:ref:alt` / `chr_pos_ref_alt` forms; multi-SNP haplotypes are joined.
- **Report: the high-variant-density column now reads "N in window"** (was
  "Yes (N var)"), and the legend spells out that this counts total variants in the
  surrounding window — distinct from the `Variant` column, which lists the variant(s)
  that create the individual off-target.
- **Personal-assembly storage is now one self-contained folder per individual with a
  single `metadata.json`.** `Assemblies/<individual>/{paternal,maternal}/genome/*.fa`
  plus each haplotype's `*_vs_GRCh38.chain.gz` and `*.chromAlias.txt`, described by a
  relocatable `metadata.json` (paths relative to the folder). This replaces the flat
  layout that scattered files across `Genomes/` + `LiftoverFiles/` with six hidden
  `.assembly_individual` marker files. Benefits: deleting an individual removes one
  folder and reclaims all its space (the old delete only removed markers), clear
  separation between individuals, and portable bring-your-own bundles. The old flat
  layout is still discovered for backward compatibility. New shared module
  `PostProcess/personal_assembly.py` (+ `test_personal_assembly.py`).

### Added
- **`assembly-search` annotates reconciled sites against hg38.** New optional
  `--annotation` flag (same file format, COSMIC licence gate and IntOGen handling as
  `complete-search`'s) adds an `Annotation` column to `combined_hg38.tsv` for every site
  with an hg38 coordinate (found on both haplotypes, or on one and mappable); sites with
  no hg38 equivalent get none. The web form applies the annotations enabled in
  Settings -> Annotations, like `complete-search`. In the results table the column is
  filterable and sortable like every other one. The annotation describes the *lifted*
  hg38 locus, not the haplotype's own sequence.
- **`scorer-env` command group + modular scorer environment.** `crisprme.py scorer-env
  {create,check,update,list,doctor}` manages the dedicated `cbulge` conda env (detects
  micromamba/mamba/conda, provisions the pinned CRISPR-Bulge source+weights, health-checks
  imports/weights, records state under `Annotations/.scorer_env.json`). The Docker image
  and `install_from_source.sh` create it at install time; set `build_scorer_envs=0` /
  `CRISPRME_SKIP_SCORER_ENV=1` to defer. `CRISPRME_SCORER_ENV` points CRISPRme at an
  existing/shared scorer env instead of creating its own.
- **`--compute-backend {cpu,gpu,auto,cuda,metal}` for the ML scorer** (default `cpu`;
  GPU is opt-in and always degrades gracefully to CPU). `cuda` uses a CUDA TensorFlow build
  on NVIDIA/Linux; `metal` uses tensorflow-metal on Apple Silicon **guarded by a load-time
  numerical self-test** — tensorflow-metal silently miscomputes this model's GRU kernel, so
  the scorer detects the miscompute and transparently falls back to a CPU device context
  (bit-identical scores) rather than emit wrong ones. A CPU thread cap
  (`CRISPRME_SCORER_THREADS`, default `min(16, cores)`) prevents TensorFlow oversubscription
  on many-core nodes. **CUDA is validated on an NVIDIA A100** (Linux): the GRU is numerically
  correct (~1e-5 of CPU) and scoring runs ~14.7k off-targets/s — ~1.6× the CPU rate, so a
  genome-wide worst-case (6.77M off-targets) scores in ~8 min. The Docker image accepts a
  `--build-arg scorer_backend=gpu` to bake in the CUDA scorer env (run with
  `docker run --gpus all … --compute-backend cuda`); CFD stays on the CPU alongside it.
- **New recommended default variant index: single-source, phased
  `NRG_3_hg38+hg38_1000G2021`** (published to HuggingFace). 1000 Genomes 2021,
  3,202 samples, fully phased (`data_type=genotyped-phased`) — so every reported
  co-occurrence is CONFIRMED cis with named per-sample carriers throughout (no
  PUTATIVE-from-phasing): a clean, simple default of real observed haplotypes.
  `NRG_3_hg38+hg38_1000G2021_HGDP` remains available as the broader-coverage option
  (adds HGDP's 929 individuals; hybrid confidence). The docs and CLI download hints
  now point at the single-source default first.
- **`--alt-alignments` / `--no-alt-alignments`** (`complete-search`) — explicitly
  emit or suppress the exhaustive alternative-alignments file, overriding the
  mode-driven default (off in population-level, on under `--per-sample`).
- **Index `data_type` / `phased` metadata in the registry manifest.** Each
  `reg_<chrom>.idx` now records `data_type` (`sites-only` / `genotyped-unphased` /
  `genotyped-phased` / `hybrid`) and a `phased` flag (per-database + overall),
  observed from the genotypes at build time — so tooling can identify an index's
  type without scanning the multi-GB per-sample dictionary. The variant-dataset
  selector in the web UI reads it to label each dataset (falling back to
  genotype-store presence for indexes whose manifest predates the flag). The three
  shipped indexes (`1000G2021_HGDP` = hybrid, `HPRC` = genotyped-phased, `mega` =
  sites-only) were backfilled in place on HuggingFace.
- **Report: an `Observed` column flagging off-targets supported by ≥1 real
  individual.** Values are `reference` (present in the reference genome, so carried
  by essentially every individual), `N carrier(s)` (a variant site carried by N
  named individuals in a genotyped panel), `observed` (a single AF>0 variant —
  carried by ≥1 individual by definition, even where carriers can't be named), or
  `putative` (a multi-variant combination whose cis co-occurrence cannot be
  confirmed). On a genotyped index the carrier roster is populated in both analysis
  modes; under `--per-sample` it is pruned to the EXACT cis carriers, so the column
  cleanly separates genuine haplotypes from worst-case reconstructions. The
  recommended validation panel now **prioritizes observed (real-carrier) sites**
  among equally-severe candidates — as the first tie-break *after* worst-case
  severity, so a strictly-worse reconstructed site is never displaced (worst-case
  coverage preserved), and the panel summary reports how many selected sites are
  observed. On a sites-only panel (e.g. `mega`) the `N carrier(s)` value and the
  tie-break are inactive (no per-sample roster) but the column is still shown; it is
  dropped only for a reference-only run.
- **`assembly-search --assembly-individual <name>`** — resolve both haplotypes'
  genome/chain/chromAlias from a registered `Assemblies/<name>/` bundle instead of
  passing the six paths explicitly (the six flags still work, incl. the legacy layout).
- **`assembly-search --max-total-edits <N>`** — override the total mismatch+bulge
  budget for the per-haplotype searches. The default is unchanged (the full
  `mm + bDNA + bRNA` budget — a personal assembly is a plain resolved genome with no
  IUPAC-variant lattice, so it does not need `complete-search`'s variant-density cap of
  4), but the override lets you tighten or widen it explicitly. Also fixes reuse
  detection so a re-run with the same parameters reuses the prior per-haplotype search.
- **`assembly-search` run history + self-describing jobs.** Each assembly-search job
  now records its parameters (individual, guide, PAM, edit budget, mode) alongside the
  results, and the web **History** page lists past assembly-search runs next to the
  standard searches so they can be reopened.
- **Bring-your-own personal assembly** — the "Add a personal assembly" Settings card has a
  file-picker to upload a `.zip`/`.tar.gz` bundle (one top-level `<individual>/` folder + a
  valid `metadata.json`); it is extracted, validated, and registered
  (`personal_assembly.import_archive`). Extraction is path-traversal-safe (rejects
  absolute / `..` members and tar symlink/device entries, and verifies every member stays
  within the staging directory).
- **Single canonical installer** — the clickable-app `install.sh`/`install.ps1` now live
  only in the served GitHub Pages repo (`pinellolab/CRISPRme` `docs/`); the drift-prone
  duplicate under `install/` was removed and replaced with a pointer README. Docs clarify
  that only the whole-genome variant-aware search needs ~64 GB RAM (many current laptops
  have it); reference-only / single-chromosome / region searches fit ~16 GB.
- **Direct haplotype-vs-haplotype reconciliation for `assembly-search`.** A
  subset of each haplotype's non-mappable (no hg38 equivalent) off-target
  predictions are now resolved by aligning the two haplotype genomes
  directly to each other (`minimap2`/`impg`), independent of `liftOver`.
  A prediction is only merged into the new `both_haplotype_private`
  category when both a single unambiguous alignment hit and mutual
  (bidirectional) reciprocal confirmation hold — real, measured directional
  asymmetry between haplotypes required this over a simpler one-directional
  check. `minimap2`/`impg` are new required dependencies for
  `assembly-search` (`check_impg_available()` mirrors the existing
  `check_liftover_available()` gate). 92/92 tests, real-data verified. The
  live results page and the static combined report both surface the new
  category: the "Both haplotypes" haplotype-coverage bar now has a real
  unmapped segment (previously hardcoded to 0, since the category didn't
  exist yet), and the live page's summary stats gained a "Found in both
  haplotypes, non-mappable to hg38" card. Reports from before this
  category existed render unaffected (the new count defaults to 0).

### Removed
- **The legacy vendored RandomForest ML scorer and azimuth are removed.** The 276 MB vendored
  RandomForest model (predictors archive, `dnaShape.pkl`, and its scorer module), the whole
  `PostProcess/azimuth/` tree (already inert / never invoked), and their now-unneeded
  scikit-learn 1.1.3 / numpy 1.24 pin are deleted. CRISPR-Bulge is now the ML scorer (see
  *Changed*); CFD's small lookup pickles (`mismatch_score.pkl`, `PAM_scores.pkl`) are
  version-agnostic and unaffected. `--scorer` is gone (the scorer is always CRISPR-Bulge); the
  internal `CRISPR_BULGE_*` column names are kept for back-compat only.
- **Legacy per-file personal-assembly upload in Settings.** The old "Add a personal
  assembly" card that took the six individual files (two genomes, two chains, two
  chromAlias) one at a time is gone; personal assemblies are now added as a single
  self-contained `.zip`/`.tar.gz` bundle (see *Bring-your-own personal assembly*
  above), matching the one-folder-per-individual storage layout. The CLI still accepts
  the six explicit paths for scripted use.

### Fixed
- **A genome delivered as one multi-sequence FASTA file no longer silently produces an
  EMPTY result.** CRISPRme identifies chromosomes by FASTA *file name*, one sequence per
  file (as the README requires), but CRISPRitz happily indexes and searches a single
  multi-sequence file -- so a UCSC assembly with no per-chromosome archive (e.g. the pig
  `susScr11`, `bigZips/susScr11.fa.gz`) ran to completion and then reported "No
  off-targets found" even with tens of thousands of raw hits, because the whole genome
  was treated as one "chromosome" named after the file. Now: `download` /
  the Data Manager split such a download into one `<sequence>.fa` per sequence; the
  input validator and the pipeline itself refuse a multi-sequence genome folder up front
  with the exact fix (`python PostProcess/genome_layout.py --split <genome_dir>`, which
  also repairs an existing folder -- rebuild any index made from the old layout); and the
  pipeline no longer reports success when the search found raw hits but none survived
  post-analysis (it fails with an explanatory error instead). New
  `PostProcess/genome_layout.py` (+ `test_genome_layout.py`); the layout check reads one
  header line per file, so it adds no measurable time to a search.
- **A search that genuinely finds nothing now says so on the job status page** (green
  "Finished: no off-targets were found ...", later steps marked "Not needed") instead of
  leaving "Merging Targets" and the rest as "To do" indefinitely.
- **The Result Summary matrix no longer shows bulge rows `0..5` for a reference-only
  search that only reaches 2 bulges.** The per-guide count file always carries a
  reference block and an all-zero variant block; the page only split the two blocks for
  searches with variants. A reference-only job now shows just its reference block.
- Removed two Dash dev-mode prop-type warnings on the results page (invalid extra keys in
  a `DataTable` `css` entry; a hidden radio's options passed as `[labels, values]`
  instead of one list of `{label, value}`). No visible change.
- **`complete-test` no longer relies on on-demand index building.** The smoke test ran a
  variant `complete-search` that expected an index to be built on demand — a path that was
  gated off (it produced incomplete dict-less tiers), so `complete-test` failed. CRISPRme does
  **not** build an index automatically: `complete-test` now checks for a prebuilt index and, if
  none is present, prints clear guidance to **download** one (`crisprme.py download --what index
  --index-name …`) and exits cleanly without downloading test data or building anything — the
  user decides which index(es) to fetch (as the web instructions already recommend). When an
  index is present it is used via `--index-path`.
- **Web interface now boots on the modernized environment.** The Dash cache was configured
  with the Flask-Caching **1.x** short-name `CACHE_TYPE: "filesystem"`; Flask-Caching **2.x**
  (pulled in by the un-pinned, modernized web stack) removed the short-name aliases and expects
  the backend class name, so `filesystem` raised `ImportStringError` at import time and the whole
  web app failed to start (`crisprme.py web-interface` and the served site). `CACHE_TYPE` is now
  `"FileSystemCache"`, which resolves on Flask-Caching 2.x (and remains valid on 1.10+).
- **Web results page no longer crashes (or silently drops a plot) when the CRISPR-Bulge
  filter is selected.** The filter dropdown value is the hyphen form `CRISPR-Bulge`, but the
  cached top-1000 / personal / private lolliplot files are written with the underscore token
  `CRISPR_BULGE`; the results page interpolated the hyphen value straight into the filename, so
  the personal-card page raised `ValueError('Personal and Private Lolliplots not found')` and
  the per-guide top-1000 plot vanished. The filename token is now normalized
  (`CRISPR-Bulge`→`CRISPR_BULGE`); `CFD`/`fewest` are unaffected.
- **The report now states, as a live count, how many off-targets are ≥2-bulge (N/A for
  CRISPR-Bulge).** The recommended-panel note reads "N of M off-targets are ≥2-bulge and
  therefore show `-` (N/A) in the CRISPR-Bulge column — ranked by CFD and edit distance
  instead, not dropped," so a mostly-empty ML column on a bulge-heavy run reads as expected
  behavior rather than missing data.
- **Variant search no longer aborts during report generation** (population-distribution
  step). `process_summaries.py` writes the per-criterion sidecars using the filter-criterion
  token (`..._CRISPR-Bulge.txt`, hyphen), but `submit_job` read the population-distribution
  input — and error-path cleanup globs — with the underscore identifier form
  (`..._CRISPR_BULGE.txt`); the mismatch raised `FileNotFoundError`, wrote to stderr, and the
  `[ -s $logerror ]` guard aborted the whole run with "population distribution plots creation
  failed" on **every** search. The consumers now use the hyphen form that `process_summaries`
  actually emits.
- **`build-index-only --vcf` now accepts the same config-file form as `complete-search`.**
  `complete-search --vcf` takes a file listing VCF folder names (under `VCFs/`), but
  `build-index-only --vcf` accepted only a bare directory path — so the same flag meant two
  different things. `build-index-only` now accepts **either** a VCF directory (unchanged) **or**
  a one-line config file naming a folder under `VCFs/`, with a clear error if the listing names
  more than one dataset (build each separately / merge first). Help text + README updated.
- **`complete-search`'s "build the index first" hint now shows the correct flags.** The error
  told users to run `build-index-only ... --bMax <N>`, but that command reads `--bDNA`/`--bRNA`
  (and ignores `--bMax`), so following the hint verbatim silently built nothing. The message now
  says `--bDNA <N> --bRNA <N>`.
- **Report ≥2-bulge N/A wording is precise.** The scores legend said such off-targets are
  "shown as -1"; the report tables actually show `–` (only the raw `integrated_results.tsv`
  records `-1`). The legend now states both.
- **`assembly-search` no longer crashes when a haplotype has zero off-targets.** A
  haplotype whose search finds no hits on the assembly is a legitimate result, not an
  error; reconciliation now treats it as an empty set — every locus on the other haplotype
  becomes heterozygous-equivalent (`<other>_only`), and the empty side contributes 0
  non-mappable — instead of aborting on the missing `*_integrated_results.tsv`. Unsupported
  multi-guide runs (more than one results file) still error.
- **`assembly-search` haplotype reconciliation reads only `*_integrated_results.tsv`.**
  It previously also outer-merged in `*_all_results_with_alternative_alignments.tsv`
  and re-clustered by CFD, on the theory that `integrated_results.tsv` alone
  was missing real distinct sites. Re-derived: that theory was wrong — the
  union's "duplicates" (up to 233 rows at one locus) were alt-file-only
  representations of an already-counted site, not additional real
  off-targets, and `integrated_results.tsv` already has exactly one row per
  real physical cluster by construction. The representative-selection
  criterion is also now consistently fewest-mismatches+bulges (matching
  `merge_contiguous_targets.py`'s own choice) rather than highest-CFD at
  every call site. Real genome-wide effect on a real dataset: net one fewer
  `both` row (a duplicate collapsing), zero effect elsewhere. 58/58 tests.

## [2.5.5] - 2026-09-13

### Added
- **HPRC pangenome production index** (`NRG_3_hg38+hg38_HPRC`) — a third prebuilt SpCas9
  NRG variant index, published on HuggingFace alongside the genotyped 1000G-2021 + HGDP and
  the sites-only mega. It enriches hg38 with the HPRC Minigraph-Cactus pangenome decomposed
  to a per-chromosome VCF (`vg deconstruct` → `vcfbub` → `vcfwave`; 232 assembly-derived
  genomes incl. CHM13). Genotypes are **phased**, so it supports CONFIRMED cis co-occurrence
  and named per-sample carriers, and it captures pangenome-specific variation absent from
  short-read panels. Reproducible recipe: `seq_script/merge_panels/hprc_build.sh` (RAW
  registry + SNP+indel, consistent with the other two indexes). METHODS §merge documents it.
- **`assembly-search` web interface** (PR #48) — the diploid personal-genome search
  (paternal + maternal assembly FASTAs, liftOver-reconciled to hg38; no VCF) is now available
  on the website: a "Personal assembly" tab under Select genome, a parallel status-polling
  `/load` page, and a dedicated results view (`result_page_assembly`) that mirrors
  complete-search's layout for two-haplotype data (haplotype-coverage stats, reconciled
  off-target table, per-haplotype non-mappable sites, Graphical Reports). A combined
  report.zip is produced at parity with complete-search (`build_combined_report`), and a
  Settings "Add a personal assembly" card fetches an HPRC Release-2 individual
  (`download_hprc_assembly.py`) or accepts uploaded assemblies.

### Changed
- Pinned **`dash-bootstrap-components<2`** in both `environment.yml` (PR #48) **and the
  `Dockerfile`** — the Docker build installs deps directly (not from `environment.yml`), so the
  image pin is what actually reaches users. dbc ≥ 2.0.0 requires React 18 / Dash ≥ 3; this app
  targets React 16 / Dash 2.x, and the assembly-search `dbc.Tabs` do not render under dbc 2.x.
  The published v2.5.5 image ships dbc 1.7.x so the web assembly-search feature renders (the CLI
  is unaffected).

### Fixed
- `assembly-search` now passes `--max-total-edits {mm+bDNA+bRNA}` into each haplotype's
  `complete-search` (PR #47) — previously it silently used the default cap of 4, pruning
  mismatch+bulge off-targets.
- `download_hprc_assembly.py`: the `--register` path used a bare `from pages_utils import …`
  (→ `ModuleNotFoundError`, the only mode the Settings card invokes) — fixed to
  `from pages.pages_utils import …`; and the multi-GB scratch `.fa.gz` is now removed after a
  successful split and on MD5-mismatch abort (was leaking ~2 GB per haplotype).

### Verified
- HPRC index validated end-to-end (`--per-sample`): 68,057 CONFIRMED phased-cis off-targets,
  855 SNP+indel and 140 SNP+SNP co-occurring rows, with named cis carriers ground-truth-verified
  against the source genotypes (e.g. HG03579 carries chr10:12896898 `TG>T` + chr10:12896900
  `T>A` in cis, joint AF 1/464). Assembly-search validated e2e (HG01255 chr19, merged code):
  reconciliation + combined report.zip. Full web click-through: tabs render (dbc<2), Load
  Example, Per-sample gray-out survives the assembly-tab round-trip, Settings cards, assembly
  results page. HPRC download card exercised against real HPRC S3 (92 contigs, register, leak-free).

## [2.5.4] - 2026-09-11

### Added
- **IntOGen (CC0) cancer-driver genes as the default cancer-gene annotation.** With COSMIC
  now licence-gated (below), CRISPRme+ ships **IntOGen** — a compendium of cancer *driver*
  genes whose current release is **CC0** (public domain; free for academic AND commercial
  use + redistribution) — **enabled by default** as the licence-free cancer-gene flag. New
  report column `Annotation_INTOGEN` (mirrors `_COSMIC`), a default-on `intogen_drivers.hg38.bed.gz`
  track (`seq_script/build_intogen_annotation.py` maps the CC0 driver symbols to GENCODE gene
  spans), report legend, Settings label. So a default search still flags cancer-driver
  off-targets — legally — and users with a COSMIC licence add the curated Census on top.
- **COSMIC cancer annotations are now licence-gated and EXCLUDED by default.** COSMIC
  (Genome Research Ltd / Wellcome Sanger) is free for academic / non-commercial research
  but **commercial use requires a licence** ([terms](https://www.cosmickb.org/terms/)).
  Because the built-in hg38 bundle bakes COSMIC in, CRISPRme+ now **strips COSMIC features
  from the annotation (and therefore the output) by default**, on both the web and the CLI.
  The user opts in **once** (the choice persists in `Annotations/.cosmic_license.json`):
  a **Settings → "COSMIC cancer annotations (licence)"** checkbox on the web (with a link to
  the terms), or `crisprme.py cosmic-license {enable|disable|status}` on the CLI (`enable`
  asks for confirmation; `--accept` for non-interactive/Docker use). New module
  `PostProcess/cosmic_license.py` (attestation flag + row-level `_COSMIC` filter);
  `build_active_annotation` and `complete-search` consult it. (`PostProcess/test_cosmic_license.py`.)

### Changed
- **Renamed the analysis-mode control: default is now "population-level"; `--full` → `--per-sample`.**
  The measurements showed the two modes differ in **genotype resolution**, not intrinsic speed
  (on a single guide the two take the same wall time; on a sites-only panel the opt-in mode does
  nothing). So "fast/full" was the wrong framing. The CLI now runs a **population-level analysis**
  by default (no flag) and exposes an opt-in **`--per-sample`** that resolves per-sample genotypes
  into observed haplotypes (CONFIRMED cis + named carriers + exact joint AF). The web form's mode
  control is relabeled **"Analysis mode: Population-level (default) / Per-sample"**, and the
  report's Search-mode note + the `.search_mode` marker use the new names. `--per-sample` requires
  a **genotyped** panel: on a sites-only index it is a **no-op with a warning**, and the web form
  **disables** the per-sample option when a sites-only index is selected. The internal
  `CRISPRME_FAST_MODE` env var (post-analysis plumbing) is unchanged and not user-facing.

### Removed
- **`--fast` / `--full` flags removed (clean break, no aliases).** They shipped only in 2.5.3 and
  are replaced by the population-level default + `--per-sample` above. Legacy `.search_mode`
  markers (`fast`/`full`) written by 2.5.3 are still recognized when rendering old result dirs.

### Verified
- **New-user clean-room on the released v2.5.3 (image + both published RAW indexes).**
  `apptainer pull docker://pinellolab/crisprme:v2.5.3` reports `v2.5.3`; a fresh
  `download` of **both** production indexes confirms the Tier-0 registry ships
  **uncompressed (`codec=0`, RAW)** as intended (`registry_hg38_1000G2021_HGDP` and
  `registry_hg38_mega`); a fast-default `complete-search` on **each** completes `rc=0`
  and produces a `report.zip` carrying the **Search-mode note + fast caveat**. Confirms
  the two-index design end-to-end: genotyped (CONFIRMED-capable) vs mega (sites-only,
  PUTATIVE + min-AF), and that the **mega now searches indels** (32-bin fake-indel
  genome; 387 SNP+indel co-occurrence + 393 `indel_af` rows with 5-source per-dataset AF).
- **Measured fast-vs-`--full` comparison on both indexes (adversarially verified).**
  Genotyped 1000G-2021+HGDP: detection is **lossless at the window level** (fast a superset;
  the 24 "full-only" loci are 1–10 bp anchor shifts of windows fast detected); **`fast_CFD ≥
  full_CFD` with 0 violations across 3,079 shared loci**; `--full` **tightens** carrier sets
  (fast over-lists a PUTATIVE union → 1,642 distinct samples; full prunes to observed cis →
  1,447) and turns 0 CONFIRMED co-occurrence rows into **106 CONFIRMED phased-cis** rows with
  exact joint AF + named carriers. Sites-only mega: `--full` yields **0 CONFIRMED / no
  carriers** in either mode and the `indel_snp_cooc` / `indel_af` companions are
  **byte-identical** — so `--full` is meaningful only on a genotyped panel. Single-guide
  runtimes are near-equal (fast ~13.8 min vs full ~13.4 min); fast's speedup is a
  dense/aggregate-panel effect, not a per-guide one.

### Fixed
- **New-user docs pinned stale artifacts.** `README.md` copy-paste commands referenced the
  previous image `v2.5.2` → bumped to `v2.5.3`; `docs/DOCKER_QUICKSTART.md` was a v2.4.0-era
  doc with a **dead index name** (`NRG_3_hg38-dictless+hg38_1000G_HGDP`, whose download would
  fail) → fixed to `NRG_3_hg38+hg38_1000G2021_HGDP`, image tags bumped to `v2.5.3`, the mega
  index added, the "Alpha release" banner replaced, and a fast-vs-full explanation added.

### Documentation
- **METHODS §5/§8 + README** now document the *measured* fast-vs-`--full` behavior above
  (window-level losslessness, the exact worst-case CFD bound with 0 violations, carrier
  tightening, and the verified sites-only inertness of `--full`), so the fast/full contract
  is documented from data rather than design intent alone.

## [2.5.3] - 2026-09-11

### Performance
- **All indexes ship the Tier-0 registry uncompressed (raw) by default — "speed over space."**
  Registry lookups (millions per dense search, scattered across a chromosome) are now direct
  memory-mapped reads with **no per-lookup decompression** — measured **~2× faster** than the
  compressed path even with a warm cache. The genotyped build previously hard-coded zlib
  (`compress=True`); it now defaults to raw, matching the sites-only mega index, so both
  production indexes use **one consistent format**. Optional zlib block-compression (~3.5×
  smaller on disk) remains available via `CRISPRME_REGISTRY_COMPRESS=1` at build time (or
  `transcode_registry`); the reader reads either format byte-for-byte identically. The block
  cache + O(1) LRU below now serve that opt-in compressed path.
- **Tier-0 registry block-cache: ~3.7× faster dense variant post-analysis, genome-wide, byte-identical.**
  The genotyped v3 registry is zlib block-compressed (`~3.6×` smaller on disk); profiling a
  dense per-contig SNP post-analysis showed the cost had moved to lookup-time decompression —
  **`zlib.decompress` was 71% of the run** — because the decompressed-block LRU was only 8
  blocks while a dense IUPAC decomposition touches positions across the whole chromosome, so
  hot blocks were re-decompressed ~10⁶ times. The cache default is raised **8 → 4096 blocks**
  (tunable via `CRISPRME_REGISTRY_CACHE_BLOCKS`); the LRU only grows to the blocks actually
  touched, so a block being ~64 KB, this "caches the whole contig registry" for any single
  contig. **Measured** on a dense chr22 SNP post-analysis: **326 s → 89 s (3.66×), output
  byte-identical** (same md5). Sized from measured block counts — genotyped chr22 = 339
  blocks (~22 MB), chr1 (largest) = 1,868 blocks (~122 MB) — so **4096 holds every genotyped
  contig fully**, extending the speedup genome-wide (not just small chromosomes), and the cap
  bounds a pathological panel at ~256 MB/reader. The **mega sites-only index is uncompressed
  (`codec=RAW`) → unaffected** (harmless no-op). Also corrects the earlier "the ML scorer is the
  tail" assumption — the ML scorer is ~4% of the run; the registry decompression was the real tail.
- **O(1) registry block-cache LRU (`OrderedDict`).** Profiling the *indel* post-analysis with
  the enlarged cache exposed a second tail the small cache had hidden: the LRU was a plain
  list, so every cache hit did an O(cache-size) `list.remove()` — **43 s / 26 %** of a dense
  indel post-analysis at ~15 M hits. Replaced with an `OrderedDict` (`move_to_end` /
  `popitem`, all O(1)); byte-identical LRU semantics. **Indel post-analysis 167 s → 121 s**,
  and it also roughly halved the SNP path (cache=512: 89 s list-LRU → 43 s O(1)). A clean
  cache sweep shows the hot working set is tiny (plateau at ~128 blocks), so the combined
  cache + O(1)-LRU fix is **326 s → 43 s ≈ 7.6×** on a dense chr22 SNP post-analysis, and the
  4096 default is generous headroom that fills only to touched blocks (~8-40 MB in practice).

### Changed
- **Fast mode is now the DEFAULT search behavior; `--full` opts into exact enumeration.**
  The SNP variant post-analysis now reports one worst-possible representative per variant
  window by default (exact worst-case CFD; the ML scorer is a best-effort screen), instead of
  enumerating every observed haplotype — so a search stays tractable on dense / aggregate
  panels out of the box (the full enumeration was measured 49 h+ without completing on a
  4×-density panel). **Trade-off: per-sample carriers, CONFIRMED cis phasing and exact joint
  allele frequency are NOT computed in fast mode** — pass `--full` (CLI) or pick **Full** in
  the web search form for that per-sample resolution (recommended for genotyped panels /
  clinical validation). `--fast` is retained as a deprecated no-op alias. The web search form
  exposes a **Search mode** control with an inline explanation, and the shareable report now
  carries a **Search mode** row stating which mode was used and its implications. SNP+indel
  co-occurrence is unchanged by the search mode. A launch-time message and the report note
  make the carrier trade-off explicit (never silent). Mechanics unchanged: the resolved mode
  propagates through the post-analysis subprocess tree via `CRISPRME_FAST_MODE`
  (`0`=full, `1`=fast); a direct `new_simple_analysis.py` call still defaults to full, so unit
  tests and the byte-identical guarantee for the enumeration path are unaffected.

### Added
- **Parallel ML scoring (opt-in, default OFF)** — prototype
  that removes the per-contig ML-scoring tail (one large chromosome's worker running
  serially long after the others finish). The per-contig post-analysis pool is unchanged; this
  parallelizes the CPU-bound per-target **feature build** (`get_features`) — the genuinely
  serial part — at the finest seam across a small bounded **fork** pool.
  The model stays in the parent (children only build features). **Bit-identical feature
  matrix by construction** (a feature row is a pure per-target function; contiguous,
  order-preserving chunks) and default OFF ⇒ output + process count unchanged. Fork (not spawn)
  because the post-analysis entry points run their main at module top level. Measured
  feature-build speedup ≈ 3.8× at 8 workers. The model's
  `predict` is left untouched — the pickled predictors already carry `n_jobs=-1` (all cores), so
  it is already parallel (and, as a result, non-deterministic at the raw-float level: two serial
  runs differ ~5e-17, identical to the emitted 3 decimals — the ML scorer's output has always been
  reproducible only to the emitted precision, which this preserves).

### Fixed
- **HuggingFace download resilience against rate limits (HTTP 429).** A first-time,
  unauthenticated `crisprme download` of the many-small-file indices could hit HF's
  "Too Many Requests" and abort the whole download. The downloader now retries transient
  429 / 5xx responses with exponential backoff (honoring a sane `Retry-After` header) around
  both the snapshot fetch and the size-verification pass; `snapshot_download` resumes, so a
  retry only re-pulls what's missing. 4xx / auth errors still fail fast. Tunable via
  `CRISPRME_HF_MAX_RETRIES` (set to `1` to disable). Authenticating with an HF token still
  avoids the limit entirely.

## [2.5.2] - 2026-09-09

### Added
- **Two-pass fast mode (`complete-search --fast`, opt-in)** for dense / aggregate variant
  panels where per-haplotype enumeration is intractable (measured **49 h+ without
  completing** on a 4×-density 1000G+HGDP panel). Instead of enumerating the 2^k IUPAC
  haplotype lattice per window, it emits a small set of **worst-possible representatives**
  (reference + minimum-edit + maximum-CFD), propagated to the whole post-analysis via
  `CRISPRME_FAST_MODE`. Validated **lossless for locus detection** and **non-understating
  for the worst-case score** against the slow full-enumeration path on a real chr22
  1000G-2021+HGDP slice (0 CFD under-reports; surfaces *stronger* worst cases at 182 loci),
  and **confirmed genome-wide** (V2 non-`--fast` vs V3 `--fast` on the 2021 panel: V3 is a
  locus-level superset, **0 of V2's 1,458 CFD≥0.2 loci lost or demoted**, CFD exact-or-
  conservative, the ML scorer screen-grade only near the 0.2 line). The default (non-`--fast`) path
  is **byte-identical**. See `docs/DESIGN_2.5.1_two_pass_fast_mode.md` and METHODS §5/§8.
- **All-source "mega" sites-only index (5 datasets).** A new merged panel — 1000 Genomes
  2021, HGDP, gnomAD v4.1, TOPMed, All-of-Us — built directly from each source's aggregate
  `INFO/AF` (these carry no shared samples to reconstruct cross-source haplotypes), with
  per-dataset AF plus a per-site **`AF_max`** (the maximum across sources) as the reported
  global frequency. `merge_mega_sites.sh` + `build_mega_registry.py` compile the Tier-0
  registry directly from the frequencies (byte-identical binary; SNPs, with an indel-AF
  companion store), and the enricher tolerates sites-only VCFs. See METHODS §2/§3.
- **Report companions for aggregate panels.** The report now bundles the per-dataset
  **`indel_af.tsv`** companion (indel allele frequencies by source) alongside the SNP+indel
  co-occurrence TSV, and renders carrier / homozygote frequencies as **"NA"** for aggregate
  (sites-only) groups — where only allele frequencies exist and per-individual carrier counts
  are undefined — instead of fabricating numbers.
- **`download` always ships the shared reference index** alongside a variant index, so a
  reference-genome scan (or an on-demand variant-index rebuild) works immediately after a
  download with no separate build step.
- **SNP+SNP co-occurrence companion (`<output>.snp_snp_cooc.tsv`).** The SNP-side analogue
  of the SNP+indel co-occurrence companion: one joinable row per emitted variant off-target
  that USES ≥2 co-occurring SNP alt alleles, recorded from BOTH the observed-haplotype
  enumerator (genotyped panels → `CONFIRMED`/`PUTATIVE`, exact phase) and the registry-only /
  capped finalizer (sites-only panels → `PUTATIVE`). Reports the phase, a conservative
  `MinAF_bound` (the minimum participating marginal AF — a valid upper bound on the joint cis
  AF for both phases), and the observed carriers (`NA` on the sites-only path). Gated on a
  variant registry being present, so a legacy dict install is byte- and allocation-identical.
- **SNP+indel PUTATIVE co-occurrence on sites-only panels (mega).** The SNP+indel
  co-occurrence emission previously wrote a row only when cis carriers were countable, so on
  an aggregate sites-only panel (no per-sample genotypes) an indel + used SNP alt that
  co-occur at a locus produced no row. It now emits a `PUTATIVE` row with the conservative
  `min`-AF joint bound (over the indel `AF_max` + each used SNP's registry AF) and `NA`
  carrier fields. Gated on genotype ABSENCE, so a genotyped panel's real no-cis-carrier call
  is never turned into a phantom row.
- **Lossless dense-region worst-case haplotype (`CRISPRME_LOSSLESS_DENSE`, default ON for
  sites-only).** In a capped dense window the min-mismatch representative can be a strict subset
  of a genuine carried haplotype, so a sites-only off-target requiring ≥4 co-occurring variants
  on one haplotype could be dropped. The registry-only (sites-only) path therefore also emits
  the full co-located variant union — the maximal PUTATIVE haplotype — as an extra
  representative, bounded (not the 2^k lattice) and gated by the finalizer's own mm/PAM budget
  so nothing over-budget or PAM-invalid is emitted. The effect is **scoped to sites-only**
  (`registry_only_mode`), so it is **byte-identical for every genotyped / legacy / dict install**
  (those never enter the branch, and the genotyped path is already lossless via the observed
  enumerator). It is **on by default** so the sites-only panel fulfils "don't miss a region";
  set `CRISPRME_LOSSLESS_DENSE=0` to opt out (sites-only reverts to a greedy representative
  only). A per-sample union on the genotyped path is intentionally *not* done — it would risk
  phantom trans-as-cis haplotypes.

### Performance
- **ML scoring: load the model once + skip eager per-pentamer work.** The 276 MB
  RandomForest ensemble was re-`pickle.load()`ed on every scoring batch (both the SNP and
  INDEL post-analysis); it is now cached at module scope and loaded once per process.
  Separately, `get_features` no longer runs an eager per-pentamer `re.sub` + `random.choice`
  on N-free windows (guarded behind `if "N" in ...`), which also removes a latent
  nondeterminism from the hot path. Both are **byte-identical** at the reported score
  precision (validated against the shipped model); `get_features` micro-benchmarks ~1.6×
  faster. The dense-panel INDEL post-analysis remains dominated by single-threaded per-target
  ML-scorer compute (profiled scoring-bound, not enumeration-bound); parallelizing it is tracked
  separately.

### Fixed
- **Post-analysis no longer deadlocks at high thread counts.** A genome-wide variant
  post-analysis launched with a large `--thread` (e.g. 200 on a 200-core host) could hang
  indefinitely: a `multiprocessing.Pool` with hundreds of workers makes every worker inherit
  every other worker's internal sentinel pipe at fork, so the pool's join never finalizes
  (all per-chromosome tasks complete, the parent hangs in `pool.map` forever). Both the SNP
  and indel post-analysis pools now cap the worker count (default 32, override
  `CRISPRME_POSTPROC_MAX_WORKERS`) — no speed loss (post-analysis is I/O-bound, one
  subprocess per worker) and no deadlock.
- **Mega (all-source) index hardening.** Resolved 17 adversarial-review findings in the
  sites-only aggregate index path and de-duplicated colliding indel registry keys.
- **Clear pre-flight error when a variant search has no prebuilt index.** `complete-search
  --vcf` without a prebuilt index used to fall back to a legacy on-demand enrichment that
  builds a classic per-sample dict WITHOUT the dict-less tiers (registry/genotype) and
  could leave the indel coordinate map (`log_indels`) empty — crashing the variant/indel
  post-analysis ~30 min in with a cryptic `FileNotFoundError: log<chrom>.txt`. It now
  detects the missing tiers per dataset up front and stops immediately with an actionable
  message pointing to `download --what index` (recommended) or `build-index-only` first.
  Override for advanced/legacy on-demand builds with `CRISPRME_ALLOW_ONDEMAND_BUILD=1`.
- **Warn when SNP+indel co-occurrence is requested but the registry tier is absent.** The
  pre-flight guard accepts either the classic per-sample dict OR the dict-less registry, but
  co-occurrence needs the **registry** specifically. A classic-dict-only index (e.g. a local
  `build-index-only` run **without `--samplesID`**) previously ran cooc as a **silent no-op**;
  `complete-search` now prints a WARNING at launch naming the datasets missing the registry
  tier, so the missing co-occurrence output is no longer silent.
- **Fast-mode worst-case CFD is now exact on every path.** CFD is position-weighted, so the
  fewest-mismatch representative does not maximize CFD; fast mode now also emits the exact
  **maximum-CFD** representative (per-position argmax + bounded brute-force for the joint
  two-base PAM factor). On the **legacy dict / aggregate-panel (mega) path** this closes a
  **threshold-crossing** under-report (up to **0.14** CFD). Cross-checked against an
  independent factorized CFD oracle (4,000 random windows, joint-PAM case included) and a
  real CFD-scored multiallelic fixture.

### Notes
- In fast mode, **CFD is the exact worst case; the ML scorer is best-effort** (a non-factorizable
  RandomForest). On a chr22 1000G-2021+HGDP slice every ML-scorer ≥ 0.2 off-target was reported
  at full strength (under-reporting ≤ 0.04, sub-0.19 tail). **Genome-wide the ML-scorer tail is
  heavier:** ~5 % of ML-scorer ≥ 0.2 loci can drop below 0.2 under `--fast` (largest gap ~0.12),
  while **CFD had zero ≥ 0.2 losses** (V2-vs-V3 GW matrix). So `--fast` CFD is a safe
  actionable gate but **the ML scorer is a screen** — run **without** `--fast` for a guaranteed
  per-haplotype ML-scorer worst case / an ML-scorer action gate.
- **`--fast` scope + index/version compatibility.** `--fast` accelerates only the SNP
  post-analysis; the indel post-analysis is single-threaded and **unaffected** by it (and the
  `indel_snp_cooc.tsv` companion is byte-identical with/without `--fast`). The feature-on 2021
  index requires CRISPRme **≥ 2.5.0** — stock 2.4.0's indel post-analysis fails on it (2.4.0
  users use the 2019 / `-dictless` indices). The **mega** index currently searches **SNPs
  only** (its fake-indel genome is not built); searchable indels + PUTATIVE
  co-occurrence-without-genotypes (SNP+SNP and SNP+indel possible haplotypes from AF) are
  planned for **2.5.2**.
- **Multi-indel residual (documented):** the indel search materializes one indel per fake
  contig, so an off-target needing **≥ 2 co-occurring cis indels in one protospacer** is not
  a candidate (pre-existing single-indel-search property). Low-frequency: **~1–2%** of indel
  loci after repeat-masking/dedup; genuinely-missed off-targets **~0.1–0.2%**, all at the
  weakest (≈0-CFD) edit-budget ceiling.
- **`--fast` does NOT change SNP+indel co-occurrence.** `--fast` collapses only the *SNP*
  representative emission in `integrated_results.tsv`; the `indel_snp_cooc.tsv` companion is
  produced by the indel post-analysis' cis-phasing pass over the genotype tiers, which `--fast`
  does not touch. Measured on the completed genome-wide matrix (2021 panel, `--fast` vs
  non-`--fast`, guide TGCTTGGTCGGCACTGATAG): the two `indel_snp_cooc.tsv` files are
  **byte-identical** (same MD5, 2,729 rows, 843 CONFIRMED / 1,886 PUTATIVE, full per-sample
  `cis_samples` + joint-AF in both). Per-sample cis attribution is preserved in fast runs.
  (Corrects an earlier note that claimed `--fast` collapsed cooc to representatives only.)

## [2.5.0] - 2026-09-01

### Added
- **SNP+indel co-occurring off-targets — now enabled by default** (opt out with
  `CRISPRME_INDEL_SNP=0`; previously experimental/opt-in). Detects off-targets that
  require BOTH a nearby SNP **and** an indel on the same haplotype within a
  protospacer window — a class the classic two-pass search could not see. The build
  compiles a per-chromosome **phased indel genotype store** and overlays SNP IUPAC
  codes onto the fake-indel genome, so the indel search surfaces SNP+indel
  haplotypes; post-analysis reports **CONFIRMED-cis** (phased) and **PUTATIVE**
  (unphased) co-occurrences with per-sample carriers + joint allele frequency, and
  the shareable report bundles `indel_snp_cooc.tsv` and surfaces a
  "SNP + indel cis co-occurrences (N confirmed-cis)" section.
- **New 1000G-2021 + HGDP NRG variant index** published to HuggingFace
  (`NRG_3_hg38+hg38_1000G2021_HGDP`): 3,202 high-coverage phased 1000G samples +
  929 HGDP. `download --what index` yields a searchable, variant-ready dict-less
  install (registry + genotype + phased indel-genotype tiers bundled).
- Shareable report: publication-grade inline **vector SVG** figures.

### Changed
- **Dict-less observed-haplotype enumerator** replaces the legacy 2^k IUPAC lattice +
  greedy cap on the variant post-analysis path: every haplotype real individuals
  carry is emitted (sensitivity-first, **no truncation**), and dense/hypervariable
  windows are logged to `high_variant_density_regions.bed` for visibility rather
  than dropped — resolving the phased multi-SNP haplotype under-report on the
  default path. (Exhaustive worst-case coverage of *unobserved* haplotypes in dense
  windows remains a documented, flagged limitation; a lossless two-pass fix is planned.)
- `--max-total-edits` pruning now emits a WARNING and persists a `Pruning_note`
  into the run params so the "deep off-targets were pruned" signal reaches the
  report bundle.

### Fixed
- **Atomic per-chromosome build writes + integrity-checked resume** for the Tier-0
  registry, Tier-1 genotype, and phased indel-genotype stores: a SIGKILL/OOM
  mid-write no longer leaves a truncated file that a restart accepts as "done" (a
  silent-truncation class that had shipped a short chr1 indel-genotype store).
  Writers use tmp + `os.replace`; resume verifies integrity, not mere presence.
- Report: high-variant-density region count is **deduplicated** (was inflated by
  duplicate per-chromosome rows), and the co-occurrence TSV is deduplicated (the
  writer emits a row per alignment pass). Population-summary companion **degrades
  gracefully** (emits an NA-frequency row) instead of dropping multi-variant rows
  on a registry-only install.
- Pre-flight guard + build-time auto-fix so an over-listing `--samplesID` can no
  longer inflate the AN denominator (which deflated every reported allele frequency).

## [2.4.0] - 2026-08-20

### Added
- **Dict-less variant index is the default distribution.** The shipped SpCas9
  (NRG) variant index (`NRG_3_hg38-dictless+hg38_1000G_HGDP`, 1000G + HGDP)
  replaces the 152 GB per-sample SNP dictionaries with the compact Tier-0
  allele registry + Tier-1 genotype store — a ~16 GB download that searches out
  of the box with correct allele frequencies, rsIDs, per-individual Samples, and
  population summaries. See `METHODS.md`.
- **Shareable off-target report** (`generate-report`, auto-run at the end of
  `complete-search`): a single self-contained, branded `report.html` with an
  annotation / COSMIC legend plus a top-N table for validation. The web results
  page now shows a one-click **Download Report (.zip)** button in place of the
  three raw result-file links, and the CLI prints an "open the report" hint.
- **COSMIC cancer-gene annotation on by default.** The built-in functional-region
  bundle is now `dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz` (ENCODE SCREEN v4
  cCREs + COSMIC Cancer Gene Census tiers); results carry an `Annotation_COSMIC`
  column. Legacy bundles remain supported via automatic fallback.
- **Observed-haplotype enumerator** (dict-less multi-variant path): multi-variant
  off-targets are enumerated only for haplotypes actually carried by sampled
  individuals (CONFIRMED = phased, PUTATIVE = unphased / mixed), removing phantom
  combinations. Gated on the Tier-1 genotype store.
- `download --what all` on hg38 also fetches the default reference index
  (`NRG_3_hg38`) so a reference-genome scan works with no on-demand index build.
- **Turn-key CLI search after a download.** `download --what index` now writes the
  `list_vcf.txt` / `list_samplesID.txt` list files (the ones the web form builds
  per-search) at the install root, so `complete-search --vcf list_vcf.txt
  --samplesID list_samplesID.txt` works out of the box — no hand-written config.
  A "Run a search from the command line" section is added to the Docker
  quickstart, README and the landing site, with the `generate-report` step.
- Manuscript-level `METHODS.md` (dict-less model, VCF homogenization / merging,
  AF estimation, phased / unphased / mixed haplotype scanning, variant-density
  control, annotations, report) and README "what's new" pointers.
- **Perfect-match (0-mismatch) multiplicity flagging.** A guide with more than one
  perfect genomic match (0 mismatch, 0 bulge) has no a-priori on-target -- each is
  an equally-efficient candidate cut site. The report **and** the web results page
  now force EVERY 0-mm site to the top of the validation panel (never truncated),
  add a `Perfect_match` column to the curated tables, and show a prominent red
  "no unambiguous on-target" banner listing the sites (an amber "presumed
  on-target" note when there is exactly one). Previously all 0-mm sites were
  bucketed as "the on-target" and excluded from the off-target set and the panel
  with no warning -- so a perfect-match off-target, the highest-risk class, was the
  one thing the report never surfaced.

### Fixed
- **Web job launch crashed on special characters in the job name.** A job name
  with shell / path metacharacters (e.g. `SBDS(T>C)`) was interpolated raw into a
  `mkdir` run through `/bin/sh`, aborting the launch (`Syntax error: "("
  unexpected`, HTTP 500 in `change_url`). The name is now sanitized to a
  filesystem/shell-safe charset, and the results directory + queue file are
  created without a shell (`os.makedirs` / `open`).
- **Combined allele-frequency denominator in the shipped dict-less index.** The
  registry's global panel size was built from an over-listed sample list
  (AN = 8858) rather than the VCF-resident panel (1000G 2548 + HGDP 929 = 3477 →
  AN = 6954), deflating combined MAF by ~27 %. The published registry now reports
  the correct combined AF (AC / 6954); allele counts were already correct. A
  singleton reads 1 / 6954 = 1.44e-4.
- **Annotation sorting is read-only-install + concurrent-job safe.**
  `_sort_annotation` / `_process_personal_annotation` build the sorted / merged
  annotation in a per-invocation temp dir instead of decompressing and
  overwriting files in the shared install `Annotations/` directory.
- **Dict-less unphased multi-variant off-targets: enumerate sub-combinations.**
  The observed-haplotype enumerator reported only the maximal-*union* variant set
  for an unphased individual, which hides a valid off-target when a variant
  *breaks* the target (e.g. one that disrupts the PAM) — the sub-combination that
  keeps the reference allele at that column (a real off-target under one possible
  phasing) was dropped. Unphased (and cross-phase-set) individuals now enumerate
  every non-empty subset of their own carried variants (never cross-individual
  chimeras); the mismatch/PAM gates prune out-of-budget subsets and the enumerator
  dedups shared subsets, bounded by `CRISPRME_IUPAC_CAP`. Recovers the missed
  off-targets with correct MAF + samples, with zero change to previously-reported
  rows or to the phased (confirmed-cis) path.
- **Registry-only (`--no-genotypes`) installs no longer drop variant off-target
  sites.** With a Tier-0 registry but no per-sample dict and no genotype tier, the
  variant finalizer's "≥1 carrier" guard silently discarded every variant-created
  off-target. Such sites are now emitted as degraded rows (Samples = `NA`) that
  still carry the creating-variant's registry rsID / AF, so the risk is surfaced
  without per-sample resolution. Gated on the registry-only mode, so legacy,
  registry+dict, and dict-less-with-genotypes installs are byte-identical.
- **`complete-test` sample-ID download.** The github fallback URL was built with a
  double slash (`…/data//samplesIDs/…`, a redirect the downloader could stumble
  on); it now normalizes to a single slash.
- **`download` prefers the corrected dict-less variant index.** Requesting a
  variant index by its bare (legacy dict-based) name now transparently resolves to
  the `-dictless` companion when one exists on the repo — both install to the same
  folder, so old links / muscle-memory get the smaller, combined-AF index.
- **Annotation sorting survives a small or full `/tmp`.** `_sort_annotation` /
  `_process_personal_annotation` now stage intermediates on a roomy writable disk
  (`$CRISPRME_TMPDIR`, else the working/output dir) instead of the default `/tmp`,
  which is tiny on many HPC/container setups.
- **Dict-less never misses a high-variant-density region.** In a capped dense
  window the observed path emitted only the real observed haplotypes (per-individual
  unions) and logged the region to `*.high_variant_density_regions.bed`; when those
  unions all exceeded the mismatch budget the region surfaced ONLY in the BED with no
  off-target ROW in the results (the dict path always reports a greedy representative
  there). The observed path now also emits the same greedy min-mismatch representative
  (argmin over the window's alleles) per capped region, so every dense region always
  surfaces ≥1 off-target row at parity with the dict path (verified genome-wide).
- **Dense-region transparency.** A new `High_variant_density_region` column in
  `integrated_results.tsv` flags each off-target that falls in a dense window,
  noting that a greedy worst-case alignment is reported and additional haplotype
  alignments may exist, and gives the FULL IUPAC protospacer (every variant column
  as its ref+alt ambiguity code, also added to the `.bed`) so a user can see all
  alleles in the window and dig into the other possible alignments.
- **Deterministic off-target representative.** When two alignments of a cluster
  tied exactly on CFD and mismatches+bulges, the reported "highest-CFD
  representative" fell to enumeration order, so the dict and dict-less paths (which
  enumerate a locus's alleles in different orders) could show a different
  representative *coordinate* for a small fraction of clusters (identical cluster,
  carriers and CFD). The greedy dense-region representative and the cluster
  representative selector now break exact ties by an intrinsic key (smaller alt
  allele; aligned-DNA + genomic position), so the representative is
  order-independent — a no-op on every already-unique cluster.
- **Dict-less correctly omits dict phantom off-targets (verified).** A genome-wide
  dict-vs-dict-less comparison leaves a handful of variant off-targets that the
  legacy dict path reports and the dict-less path does not. These are NOT missed
  regions: they are the dict's cross-variant *chimeras* — an off-target attributed
  to carriers who, in their actual (phased) haplotype, also carry an additional
  variant in the window that breaks the alignment, so no real individual carries the
  off-target. The dict-less observed enumerator (which reconstructs each individual's
  real haplotype and every sub-combination) correctly emits every off-target a real
  haplotype creates and drops these phantoms — it is *more* accurate than the dict
  here, not less (see §3/§4 of `METHODS.md`, and #118/#120).
- Report polish: combined-panel MAF is spelled out in the legend, the Section-3
  population bar no longer counts the on-target, duplicate reference rows are
  collapsed, and the section-numbering docstring matches the emitted sections.
- Doc/CLI accuracy: the Docker quick-start + web-interface guide use the v2.4.0
  image and the `-dictless` index name; `--max-total-edits` help states its real
  default (4); the web "Load Example" picks the installed default PAM; and a note
  documents pointing `HF_HOME` at a large disk on small-home systems.

## [2.3.3] - 2026-08-18

### Fixed
- **Bulge dropdowns could not be raised above 0 on a downloaded dict-less index.**
  The search form caps the selectable bulges at `min(index_max_bulges(reference),
  index_max_bulges(variant))`. A dict-less variant tarball ships the variant index
  but not the reference index, so the reference term was read as `0` and forced the
  cap — and therefore the bulge dropdowns — to `0`. The reference term is now
  **buildable-aware** (`reference_bulge_capacity`): the reference index is built
  on demand from the downloaded `Genomes/<ref>`, so its capacity is taken from the
  resolved index's `<PAM>_<N>` prefix instead of an absent folder. The default
  SpCas9 install now correctly offers up to 2 DNA / 2 RNA bulges.
- **Default search parameters restored to MM 6 / bDNA 2 / bRNA 2 with max-total-edits 4.**
  These are the intended out-of-the-box SpCas9 defaults (mismatches 6, both bulges 2,
  capped at 4 total edits); a prior change had drifted them.
- **A 0-bulge variant search failed on a dict-less / batteries install.** With
  `bDNA=0, bRNA=0` the indel branch ran a non-indexed CRISPRitz search of the
  **raw** fake-indel genome (`Genomes/<ref>+<vcf>_INDELS/`), which a dict-less
  install does not ship (build-time only) — producing missing `fakechr*.targets.txt`
  files and a `tail/head/rm/sed` cascade in `post_analisi_indel.sh`. The 0-bulge
  indel search now routes through the **indexed** indel genome
  (`genome_library/<idx>_INDELS/`, which the tarball does ship), matching the
  ≥1-bulge path. No behavior change for dict-based installs.
- **Population-distribution post-analysis crashed on out-of-range totals**
  (`max() arg is an empty sequence`). `populations_distribution.py` /
  `process_summaries.py` now guard the empty case (`max(..., default=0)`, an empty
  "no targets" figure) and the driver loop bound is computed from `mm + bDNA + bRNA`
  (the true edit budget) instead of the index `N`, so no row index falls outside the
  populated range.

## [2.3.2] - 2026-08-18

### Fixed
- **Self-built dict-less indexes are now self-complete for samplesIDs.**
  `build-index-only` (with `--samplesID`) writes the per-dataset and the combined
  `<vcf>.samplesID.txt` into the install (reusing the one union implementation), and
  `publish-index` bundles them into the index tarball — so a fresh `download
  --index-name <X>` + search works with no separate `--what samples`/`--what all`
  dependency (the download-side synthesis added in 2.3.1 becomes a pure fallback).
  No-op for single-dataset, reference, and dict-based indexes.

### Documentation
- **Rewrote the index-build docs for the dict-less flow.** `docs/PRECOMPUTED_INDEXES.md`
  now covers `build-index-only --vcf --samplesID` (**required** to emit the Tier-0
  registry + Tier-1 genotype tiers — without it you get a dicts-only index),
  `publish-index --dictless`, the separate `genotypes_<vcf>.tar.gz`, `download
  --no-genotypes`, the `-dictless` canonical install-name behavior, and the updated
  `manifest.json` fields (with a caveat that name-parsed fields are reference-index
  only). Added the variant-index build path to README §2.2.9, `crisprme_data_setup`
  §3.5, and `SETTINGS_DATA_MANAGER.md`; fixed an NGG→NRG example nit.

## [2.3.1] - 2026-08-18

### Fixed
- **Dict-less `download --what index` is now self-sufficient.** A standalone
  `download --what index` for a merged variant index (e.g.
  `NRG_3_hg38-dictless+hg38_1000G_HGDP`) now fetches the per-dataset `samplesID`
  lists it needs before synthesizing the combined `<vcf>.samplesID.txt`, so it no
  longer requires a prior `download --what all`/`--what samples`. No-op when those
  files are already present (the `--what all` → `--what index` path is unchanged).
- **Restored the `unit-tests` CI gate.** A colon in a workflow step name
  (`(#172: fakechrom match)`) made GitHub Actions reject `unit-tests.yml` at startup
  (a 0 s "workflow file issue"), so the unit-tests job had silently not run since the
  v2.3.0 merge (the tests themselves pass locally). Quoting the name fixes the parse;
  the full 22-step unit suite runs in CI again.

## [2.3.0] - 2026-08-18

The dict-less variant-analysis engine: replaces the ~152 GB per-sample SNP
dictionaries with compact, memory-mapped tiers, adds population-level off-target
summaries, and corrects the allele-frequency column. Backward-compatible — a
dict-based install still works unchanged.

### Added
- **Compact dict-less variant post-analysis.** A tiny, always-shipped **Tier-0
  registry** (per-(pos,alt) AC/AN + per-(db×subpop)/global allele counts + rsID,
  mmap+bisect) powers off-target detection and corrected allele frequencies out of
  the box; an optional **Tier-1 genotype store** reconstructs the exact per-sample
  Samples column. Together they replace the 152 GB per-sample dicts with ~7 GB
  (registry) + ~22 GB (genotype tier), random-access — SNP post-analysis no longer
  streams 152 GB of per-sample JSON. `build-index-only` emits the tiers; the search
  auto-detects and uses them (falling back to dicts when present).
- **Combination-aware population-summary output** — a `<output>.population_summary.tsv`
  companion per variant off-target with per-database, per-superpopulation and global
  allele/carrier frequencies, max-subpopulation AF (+label), homozygote counts and
  absolute Ns, with **dataset provenance preserved** (never conflates 1000G vs HGDP).
  Phased datasets use exact cis co-occurrence; unphased report an assume-cis upper
  bound + a labeled lower bound.
- **Dict-less HuggingFace distribution.** `publish-index --dictless` ships the
  registry in the main index tarball + the genotype tier as a separate optional
  `genotypes_<vcf>.tar.gz`; `download` fetches the genotype tier by default
  (`--no-genotypes` to skip). Published `NRG_3_hg38-dictless+hg38_1000G_HGDP` on
  `lucapinello/crisprme-data` (the dict-based `NRG_3`/`NGG_3` indexes remain the
  default). Fetch it with `download --what all` first, then `download --what index`,
  so the per-dataset `samplesID` lists are on disk when the combined
  `<vcf>.samplesID.txt` is auto-synthesized (a standalone `--what index` without a
  prior `samples` fetch leaves the combined file absent — hardening tracked as a
  follow-up).

### Fixed
- **Corrected allele frequencies.** The AF column — empty/mis-polarized for ~95 % of
  variants in the dict format (a documented 2.2.0 limitation) — is re-derived from
  AC/AN over the full panel.
- **Out-of-the-box dict-less install.** The skip-enrichment gates
  (`submit_job_automated_new_multiple_vcfs.sh`, `validate_inputs.py`) now accept a
  `registry_<vcf>/` tier in place of `dictionaries_<vcf>/`; `download` installs a
  `-dictless`-named index under its search-resolvable canonical name and synthesizes
  the combined `<vcf>.samplesID.txt` from the per-db files. Verified end-to-end: a
  fresh dict-less download finds the CPS1 off-target (chr2:210530658, CFD 0.947,
  rs114518452) with Samples reconstructed from the genotype tier and a populated
  population summary.

## [2.2.0] - 2026-08-18

First stable release of the CRISPRme+ 2.2.0 line (Python 3.11 / Dash 2.x). It
consolidates the `2.2.0-alpha.27`–`alpha.30` pre-releases (see those sections
below for the full history); the entries here are the changes since `alpha.30`.

### Fixed
- **Phased multi-SNP haplotype off-targets are no longer under-reported.** In the
  phased post-analysis path — the default for phased datasets such as 1000G/HGDP —
  `iupac_decomposition` failed to assemble the full-haplotype off-target when one
  sample carried **≥4 co-occurring variants in a single protospacer window**: the
  true worst target (fully substituted, lowest-mismatch/highest-CFD) was silently
  under-reported or dropped. The in-loop level-0 subtraction (a dedup device that
  starved the deeper combination layers) is replaced with a **deferred peel** that
  runs after the full lattice is built, so the maximal *cis* combination forms while
  per-haplotype attribution stays deduplicated. Validated byte-identical for every
  previously-correct case (unphased, phased ≤3-variant, single-SNP, >cap greedy)
  plus a real-data genome-wide no-regression diff. (#41; a long-standing defect
  inherited from classic CRISPRme, tracked there at pinellolab/CRISPRme#175.)

### Changed
- `environment.yml` now includes `ijson`, so from-source installs get the streaming
  low-RAM SNP-dict reader that the Docker image already had (without it, SNP
  post-analysis falls back to a whole-file `json.load`; results are identical, but
  RAM use and the OOM-guard estimate are higher).

## [2.2.0-alpha.30] - 2026-08-17

### Fixed
- **Indel off-targets were silently dropped since v2.1.9.** `post_analisi_indel.sh`
  subset the per-chromosome indel targets with `grep -F -w $chrom`, but the indel
  search runs on a per-chromosome *fake* genome (`pool_search_indels.py` searches and
  names its targets `fake<chrom>`), so every indel target row's Chromosome column is
  `fake<chrom>` (e.g. `fakechr22`) — which `grep -F -w chr22` can never match (`-w`'s
  left word boundary fails because `chr22` is preceded by the word character `e`). The
  per-chromosome subsets came back empty, the indel post-analysis processed nothing,
  and **all indel off-targets were dropped with a clean exit**. Both grep lines now
  match on `"$fakechrom"` (`-w` still prevents `fakechr2` matching `fakechr22`); the
  `NF >= 10` malformed-line guard that the same refactor had dropped is restored; and
  an empty subset now prints a WARNING to stdout (stderr is fatal in this pipeline) so
  the failure can never be silent again. A hermetic regression test
  (`test_indel_chrom_subset.py`) is added and wired into CI. SNP post-analysis is
  unaffected (SNP targets use real chromosome names). Thanks to @munchr-gene1 for the
  report and diagnosis (#172).

## [2.2.0-alpha.29] - 2026-08-16

### Fixed
- **Variant search without `--annotation` no longer crashes on a read-only install
  (apptainer SIF).** `post_process.sh` wrote the annotation intermediate BEDs
  (`<annot>.tmp.bed` / `.tmp.sorted.bed`) next to the annotation file; with no
  `--annotation`/`--gene_annotation` that file is the shipped empty placeholder
  `PostProcess/vuoto.txt` inside the (read-only) install dir, so the writes failed
  and the run died at "Integrating results". Temps now go to the run's writable
  output dir. As defense-in-depth, `resultIntegrator.py` guards the closest-gene
  distance parse so a missing/empty annotation field is treated as "no annotation"
  (columns stay `NA`) instead of raising `ValueError: could not convert string to
  float: ''`. The Docker/web path (real annotation, writable FS) is byte-identical.

### Added
- **Pre-flight check for unpadded guides.** A CLI `--guide` file whose guides lack
  the PAM's N-padding (e.g. the bare 20 nt `CTAACAGTTGCTTTTATCAC` instead of
  `CTAACAGTTGCTTTTATCACNNN`) previously ran the full multi-hour search then crashed
  deep in `radar_chart_dict_generator.py` (`IndexError`). The lightweight validator
  now catches this up front with an exact fix message (append/prepend N's), handling
  both 3' (SpCas9) and 5' (Cas12a) PAM orientations. The web is unaffected (it
  auto-pads guides). Covered by 10 new `check_guide_pam_consistency` tests; the whole
  `test_validate_inputs` suite is now run in the unit-tests CI (previously it wasn't).

## [2.2.0-alpha.28] - 2026-08-16

### Fixed
- **Batteries variant search no longer aborts at pre-flight validation.** The
  lightweight input validator (`validate_inputs.run_lightweight`, always-on before
  `complete-search`) hard-required `VCFs/<dataset>/` to exist and aborted otherwise —
  but a batteries-included install (`download --what index`) ships the precomputed
  variant index + per-sample dictionaries *without* the multi-GB source VCFs. The
  validator now recognizes that case: when the VCF dataset directory is absent but the
  dictionaries (`Dictionaries/dictionaries_<dataset>/` + `log_indels_<dataset>/`) are
  present, it passes the check (source VCFs genuinely not required), mirroring the
  skip-enrichment logic in `submit_job_automated_new_multiple_vcfs.sh`. A genuinely
  missing dataset (no dictionaries either) still fails loudly. Completes the alpha.27
  batteries fix: `download --index-name NRG_3_hg38+hg38_1000G_HGDP` + a variant search
  now runs end-to-end on a fresh install. Covered by two new `run_lightweight` tests.

## [2.2.0-alpha.27] - 2026-08-16

### Fixed
- **Batteries variant search is now self-sufficient (the index-only download can run
  a variant search).** The variant post-analysis needs per-sample SNP dictionaries
  (~152 GB for 1000G+HGDP) that weren't shipped, so a fresh `download --index-name
  <variant>` install failed at genome enrichment (no source VCFs). The dicts are now
  shipped **gzipped** (152 GB → ~28 GB; indel logs 18 GB → 3.3 GB) and read **on the
  fly**, mirroring the existing bgzipped-VCF pattern — no 150 GB on-disk decompress.
  - `new_simple_analysis.py` / `analisi_indels_NNN.py`: prefer `*.json.gz` / `*.txt.gz`
    (ijson streams through gzip; json.load + line reads via `gzip.open`), fall back to
    plain — backward-compatible. Bash wrappers unchanged (Python resolves the extension).
  - `pool_search_indels.py` / `pool_post_analisi_indel.py` + the `submit_job` batteries
    chrom glob: strip an optional `.gz` from `log*.txt(.gz)`.
  - `build-index-only` gzips the per-chromosome dicts it produces (pigz-preferred).
  - Verified end-to-end by `validate-benchmarks` (build gzips → search reads `.gz`) and
    a new `test_dict_gzip` unit test (publish bundles + download routes `.gz` dicts).

## [2.2.0-alpha.26] - 2026-08-16

### Changed
- **Default SpCas9 PAM is now NRG (NAG + NGG), not NGG.** The web form and the
  "Load Example" default, plus the CLI/download docs, now default to `NRG`
  (`20bp-NRG-SpCas9`) and the `NRG_3_*` indexes. NRG matches SpCas9's broad
  recognition, so **variant-created NAG off-targets are found out of the box** —
  e.g. the CPS1 off-target from the CRISPRme paper (rs114518452: chr2:210530658,
  2 mismatches + 1 RNA bulge, variant-created `TGG` PAM, CFD 0.947). Verified
  end-to-end on a from-scratch `NRG_3_hg38+hg38_1000G_HGDP` index. `_default_pam`
  prefers NRG, falls back to NGG, then the first available PAM. The `NGG_3_*`
  indexes remain available for canonical-NGG-only searches. New `NRG_3_*` indexes
  are published on `lucapinello/crisprme-data`.

### Fixed
- **Off-target search now uses all requested cores.** `submit_job` split
  `$ncpus` in half and ran reference + variant searches in parallel; the small
  reference genome finishes first, so the long variant-search tail ran on only
  half the cores. Now runs the two searches sequentially at full `$ncpus`
  (reference 44.6 → 25.6 min in testing; `searchTST` 24 → ~45 cores).
- **Freshly-built / downloaded indexes now search correctly.** `build-index-only`
  writes `.pam_build`/`.display_label` sidecars inside the index dir, but
  CRISPRitz's `-index` search requires the dir to contain only `.bin` files
  ("only .bin files" error). Added a symlink-only `.bin` view so the sidecars no
  longer break the search, regardless of how the index was built or downloaded.

## [2.2.0-alpha.25] - 2026-08-15

### Changed
- **Contacts page tidied.** Developers are now listed with the Pinello lab first
  (Luca Pinello), then the Verona/InfOmics group (Manuel Tognon et al.), then the
  Bauer lab (Linda Lin, Daniel Bauer). Comments are directed to Luca Pinello only
  (single email), and the page now says bugs should be filed as a GitHub issue.
  Also fixed a missing space after the comma in the per-lab author lists.

## [2.2.0-alpha.24] - 2026-08-15

### Changed
- **Submission page: consolidated to exactly three font sizes (Large / Medium /
  Small).** The form previously mixed ~7 inline sizes on a 10px root, which left
  helper notes rendering *larger* than the inputs they described. It now uses one
  clear hierarchy: Large `2.2rem` for the numbered section headers ("Select
  gRNA/genome/PAM/thresholds"), Medium `1.5rem` for every interactive control
  (spacer textarea, dropdowns, Load Example / Submit buttons, the "Maximum edits"
  label and form body), and Small `1.25rem` for helper text, notes and slider
  tick marks. Verified via full-page + high-DPI screenshots — no clipping or
  overflow. Cosmetic only; no change to search behavior.
- **"Max edits" slider maximum is now derived, not a magic number.** The slider
  topped out at a hardcoded 5; it now tops out at the app's mismatch ceiling
  (`MAX_MMS - 1` = 6). Rationale: mismatches are the non-index-limited edit
  dimension and the dominant search cost, so the total-edits knob should reach as
  far as the mismatch dropdown does. The installed index caps *bulges* only
  (`bMax = N - 1`, ≤2 in practice) — that limit is applied separately where
  simple-mode bulges are derived and must not shrink the mismatch-driven total.
  Default stays 4.

## [2.2.0-alpha.23] - 2026-08-15

### Changed
- **"Max edits" is now a self-sufficient single knob — bulges are derived from it.**
  Previously a variant off-target that needs a bulge (e.g. the CRISPRme paper's CPS1
  off-target rs114518452: 2 mismatches + 1 RNA bulge) was only found if bulges were
  explicitly enabled — the CLI defaulted to bulge-free, so `--max-total-edits` alone
  found no bulge targets. Now:
  - **CLI:** when `--bDNA/--bRNA` are omitted, they are derived from `--max-total-edits`,
    capped by the bulge depth the installed index supports (so `complete-search --vcf …
    --max-total-edits 4` finds up to 2mm+2bulge patterns with no bulge flags, reusing the
    installed index — never forcing a heavier build; explicit `--bDNA/--bRNA` still win).
  - **Web:** in simple mode the per-type bulge caps now track `min(max_edits, index_cap)`
    instead of a fixed 2/2, so the slider is genuinely the only control needed.
- **Consistent default cap of 4** across web slider, Load Example, CLI `--max-total-edits`,
  and the shell fallback (was 5). Four surfaces the CPS1 off-target (needs 3 total edits)
  with headroom and is the validated performance sweet spot (cap 6 was pathologically slow
  on genome-wide combined searches).
- Docs: `--bDNA/--bRNA` are documented as optional (derived from `--max-total-edits`), not
  "Required"; the variant-aware requirement for variant-created off-targets is noted.

## [2.2.0-alpha.22] - 2026-08-15

### Added
- **History page now reports the Max edits used.** The results-history table only showed
  Mismatches / DNA bulge / RNA bulge; it now has a "Max edits" column showing the total
  mismatches+bulges cap (the simple-mode slider value, or the per-type sum with an
  "(advanced)" note). Jobs predating this field show "-".

## [2.2.0-alpha.21] - 2026-08-15

### Fixed
- **Graphical Reports: every variant off-target now shows its blue "Alternative" point.**
  The top-1000 scatter drew a blue point only when a variant had a known allele frequency;
  a variant whose MAF was missing (e.g. the frequency is not annotated from the external
  AF source) was treated like a reference-only site and its blue point was suppressed. On
  the combined 1000G+HGDP panel that hid ~93% of the variant points, so the plot looked
  "all red." Now a blue point is drawn for any off-target carried by >= 1 sample, sized by
  allele frequency when known and a default size when not; only true reference-only sites
  get no blue point. This reproduces the CRISPRme Nature Genetics figure — e.g. the CPS1
  off-target rs114518452 (chr2:210530658, CFD 0.021 -> 0.947, a variant-created off-target)
  appears as the top blue point. Also fixed in the per-sample Personal Risk Card plots.

## [2.2.0-alpha.20] - 2026-08-15

### Added
- **Graphical Reports: a "top 1000 by variant effect" plot.** Alongside the existing
  score-ranked top-1000 scatter, the CFD and ML-scorer reports now also show a companion
  plot ranked by the size of the variant-induced score change (`|ALT - REF|`), so the
  variants that actually change the off-target score are foregrounded instead of being
  buried among the many that leave it unchanged. The score-ranked plot is unchanged; the
  fewest-mm+b report stays score-only. (`CRISPRme_plots.py`, shown in `results_page.py`.)

## [2.2.0-alpha.19] - 2026-08-15

### Fixed
- **Graphical Reports: the top-1000 scatter now shows the variant (ALT) points.** The blue
  ALT markers were drawn ~10x smaller than the red REF markers at the same x, so they were
  swallowed and the plot looked "all red." They now have a floored size + a black edge (and
  stay hidden for reference-only sites), so a variant that changes the CFD / ML-scorer score is
  visible at the tip of its arrow. (`CRISPRme_plots.py`, `CRISPRme_plots_personal.py`.)
- **Graphical Reports: the ML-scorer and fewest-mm+b top-1000 plots are generated again.** The
  plot generator sorted the ML-scorer plot on a non-existent column
  (`CFD_score_(highest_CRISPR_BULGE)`) and crashed with a silently-swallowed `KeyError` right after
  the CFD image, so only the CFD plot appeared. Fixed to `CRISPR_BULGE_score_(highest_CRISPR_BULGE)`.
- **Reference-only searches no longer break the Graphical Reports tab.** The population-barplot
  callback `Output` targeted a container the layout omitted for reference-only searches, which
  could fail the whole callback (radar chart included). The container is now always present
  (hidden for reference-only).
- **Personal Risk Card now shows the candidate sites.** The detail table was built only from
  *private* targets (unique to the sample), so it was empty for the common case of a sample
  with shared-but-not-private candidates. It now shows both a **Personal candidates** table
  (all off-targets the sample carries) and the **Private** table.
- `update_images_tabs` now guards an empty table selection (no crash on initial render) and
  applies the non-SpCas9 -> "fewest" criterion remap the rest of the page uses; fixed a radar
  chart `except` handler that assigned an unused variable.

## [2.2.0-alpha.18] - 2026-08-15

### Fixed
- **INDEL post-analysis: forward-ported the boundary/dense-variant crash guards.** The
  alpha.17 ML-scorer window guard was only in the SNP path (`new_simple_analysis.py`); the
  parallel INDEL path (`analisi_indels_NNN.py`) still assumed a full 29 nt window, so an
  out-of-range indel coordinate could crash post-analysis. The `!= 29` null-guard is now
  mirrored in both INDEL ML-scorer blocks.
- **INDEL CFD scoring no longer KeyErrors on an unexpected PAM.** `analisi_indels_NNN.py`
  used a raw `pam_scores[pam]` where the SNP path uses the guarded `pam_scores.get(pam,
  0.0)`; now matched (issue-#94 class).
- **CLI `--sorting-criteria` default now matches its own `--help` and the web.** It
  defaulted to `mm+bulges` but documented (and the web uses) `mm+bulges,mm`; the
  fewest/total tie-break now ranks tied targets identically on both paths.

### Changed
- **CLI and web now share the same default total-edits cap (5).** The web "Maximum edits"
  slider defaulted to 3 while the CLI `--max-total-edits` defaults to 5; the web slider
  (and Load Example) now default to 5 so a default web search and a default CLI search
  cover the same edit space.

## [2.2.0-alpha.17] - 2026-08-14

### Fixed
- **Post-analysis no longer crashes on variant-dense / chromosome-boundary targets.**
  On the combined 1000G+HGDP index the example search (and any dense-variant search)
  could abort in post-analysis with a `ZeroDivisionError` (ML scoring divided by the
  length of a 29 nt window that had been stripped empty of IUPAC codes) or an
  `IndexError` in `iupac_decomposition` (a reference window truncated at a chromosome
  boundary was shorter than the target). Both came from assuming a genome slice is always
  full length. Now an un-scoreable ML-scorer window is nulled (score −1, as for windows with
  `N`) and IUPAC positions past a truncated reference are skipped, with belt-and-suspenders
  divide-by-zero guards in the ML scorer module. Verified end-to-end on the batteries
  1000G+HGDP data: the example completes and its Personal Risk Card renders.

### Changed
- **Base editing is off by default after "Load Example."** The example now loads a
  standard (non-base-editing) search; the base-editor toggle stays on "No".
- **Larger helper text on the submission form.** The small gray guidance texts in the
  submission cards were ~10.5 px (the page root font is 10 px); enlarged to ~14 px so
  they are readable. The page's base font is unchanged.

## [2.2.0-alpha.16] - 2026-08-14

### Fixed
- **Result title is now mode-aware and no longer self-contradictory.** In simple mode
  the title listed the per-type mismatch/DNA/RNA caps *and* the total "Max edits" cap,
  which contradict when the total cap is tighter (e.g. `Mismatches 4 - DNA bulges 1 -
  RNA bulges 1 - Max edits 1`). Now a simple-mode search shows only `Max edits
  (mismatches + bulges) N` (the single control the user set), while an advanced search
  shows the explicit per-type caps. `change_url` records `Threshold_mode` (simple/
  advanced) in `.Params.txt`; older jobs are inferred (a total cap tighter than the
  per-type sum ⇒ simple) and pre-alpha.15 jobs fall back to the per-type title.
- **Dedup reuse wrote a malformed completion marker.** When a resubmission reused a
  prior clean result, the marker was written `Job\nDone` (newline) instead of
  `Job\tDone` (tab), so the dedup check and the status page's completion detection
  would not recognize the reused job as finished. Fixed to write `Job\tDone`.

## [2.2.0-alpha.15] - 2026-08-14

### Fixed
- **The result title now shows the "Max edits" cap that actually bound the search.**
  In simple mode the "Maximum edits (mismatches + bulges)" slider is the binding
  constraint, but the Result Summary title only listed the per-type mismatch/DNA/RNA
  caps — which can be looser than the total cap (and, after "Load Example", are values
  the user never explicitly chose), so the title overstated how broad the search was.
  The total-edits cap is now recorded in `.Params.txt` (`Max_total_edits`) and appended
  to the title as "Max edits (mismatches + bulges) N". Backward-compatible: results for
  jobs created before this field simply omit the clause.

### Changed
- **"Load Example" now sets the Max-edits slider (to 4) explicitly** instead of
  leaving it at the default, so the example is driven by the same total-edits cap the
  report displays and the per-type caps it fills in (4/1/1) are consistent with it.
- Docs: added mentions of the optional **email notification** (README, Docker
  quickstart, landing pages) and clarified that **Personal Risk Cards** appear only
  for variant-aware searches (landing pages, in-app help, quickstart, user guide).

## [2.2.0-alpha.14] - 2026-08-14

### Fixed
- **A resubmitted search no longer resurfaces a previously-FAILED job.** Results are
  deduplicated by search parameters; the dedup reused any matching prior job, so
  re-running a search whose earlier attempt had failed (e.g. left behind by a bug
  since fixed) returned that stale failure — surfaced in the UI as "The selected
  result encountered some errors, please remove it and try to submit again." Dedup
  now skips prior results that did not finish cleanly (non-empty `log_error.txt` or
  no `Job Done`) and runs the search fresh instead.

### Changed
- Docs: dropped the stale "peak memory is in post-processing and can exceed
  32 GB / ~64–100 GB" guidance (the alpha.12 streamed SNP-dict load removed that
  post-analysis spike); the 16 / 32 / 64 GB tiers stay.

## [2.2.0-alpha.13] - 2026-08-14

### Changed
- **Post-analysis performance** (follow-up to the streaming dict-load fix):
  - Added the `yajl` C library + `cffi` so `ijson` uses its fast `yajl2_cffi` C
    backend instead of the pure-python fallback (much faster streaming of the SNP
    dictionary).
  - The post-analysis worker cap no longer sizes per-worker RAM from the (large) SNP
    dictionary file: with streaming, per-worker peak is small, so it uses a modest
    fixed estimate and runs chromosomes in parallel again (the SNP path checks that
    `ijson` is importable; the INDEL path never loaded the big dict). Previously it
    over-estimated and serialized to a single worker.

## [2.2.0-alpha.12] - 2026-08-14

### Fixed
- **On-demand INDELS index built with a doubled `<PAM>_<N>` prefix** (regression
  from the alpha.10 indels-index-resolution change). crispritz `index-genome`
  already auto-prepends `<PAM>_<bMax>_` to the output dir, but the builder also
  added it manually, producing `NGG_2_NGG_2_..._INDELS`; detection/search look for
  the single-prefix name, so the indel search produced no output and the run failed
  with "off-targets search failed". Removed the manual prefix (let crispritz add
  it). This unblocks `validate-benchmarks` (complete-test + validate-test now match
  the brute-force ground truth: 2/2 light benchmarks). Batteries searches were
  unaffected (they use a correctly-named pre-built `_INDELS`).
- **Genome-wide variant post-analysis OOM ("Killed … EmptyDataError").** On a
  genome-wide 1000G+HGDP search, each per-chromosome worker `json.load()`ed the
  whole chromosome SNP dictionary — a chr2 dict is ~13 GB on disk and ~26 GB in
  RAM — so even one worker could exhaust a normal machine (and the concurrency
  guard defaulted to a fixed 64 GB budget / 4 GB-per-worker, over-subscribing on
  smaller hosts). `new_simple_analysis.py` now loads **only the dictionary entries
  the search's off-targets actually query** (streamed with `ijson`), dropping peak
  RAM from ~26 GB to <0.1 GB on the real chr2 dict (byte-identical results). The
  worker-cap guards now **detect the machine's real RAM** (host + cgroup limit),
  **estimate per-worker RAM from the actual dictionary sizes**, and print a clear
  "needs ~N GB / may be OOM-killed" warning instead of the cryptic cascade. Added
  `ijson` to the image.

### Changed
- Docs: corrected the in-app manual and web guide (removed the stale "up to 100
  spacers / first-100-sequences" copy; annotation is Settings-managed not a Step-3
  dropdown; email is configured in Settings, not "the server notifies").

## [2.2.0-alpha.11] - 2026-08-14

### Fixed
- **Graphical Reports population barplot never rendered.** The pipeline writes
  `populations_distribution_<guide>_<N>total_<score>_new.png`, but the results
  page read the name without the `_new` suffix, so every mismatch/bulge combo
  showed "No result found for this combination". Added the missing suffix.
- **Graphical Reports defaulted to an empty combo.** The "up to N edits" selector
  defaulted to `0` (on-target only), which is empty for typical sparse guides. It
  now defaults to the full budget (mm + bulges) — the cumulative barplot the
  pipeline only emits when it has data — so a plot shows immediately.
- **"Load Example" left the base-editing window blank.** The `be-window-start/stop`
  dropdowns start with no options, so the example's window values were dropped
  before `update_base_editing_dropdown` populated the options. Load Example now
  emits the window options atomically with the values (and passes ints, matching
  the option type), so it fills 4/8 correctly.

## [2.2.0-alpha.10] - 2026-08-14

### Added
- **Email notifications are now configurable in the app** (Settings → Email
  notifications, local mode): SMTP host/port/SSL, sender, and an app password are
  saved to a local `.email.json` (0600, password never echoed back to the
  browser). `send_mail.py` reads that config (falling back to the
  `CRISPRME_SMTP_*` env vars) and is now best-effort — it never writes to stderr
  or raises, so a mail-server problem can't fail an already-completed search.

### Changed
- **Search form polish**: the CRISPRme+ logo now sits above the first step; the
  *Load Example* button moved to the bottom of the *Select gRNA* box; larger,
  more legible fonts throughout the form; the spacer help text explains that
  multiple spacers can be entered (and points to the CLI for bulk runs); the
  *Notify me by email* box explains the one-time Settings setup.

### Fixed
- **Variant indel indexing/search now resolves the INDELS companion from the
  actually-resolved variant index** instead of reconstructing an exact
  `<true_pam>_<bMax>_..._INDELS` name. A batteries/precomputed index whose N or
  PAM differs from the request (e.g. the shipped `NGG_3` served against a
  `bMax=2` search, or a pamless `NNN` index) was not matched, so the pipeline
  attempted an impossible rebuild and crashed in `pool_index_indels.py`
  (`FileNotFoundError: .../Genomes/<ref>+<vcf>_INDELS/`). The INDELS index, its
  search path, and the on-demand builder now all key off the index's own
  `<PAM>_<N>` prefix (consistent with `build-index-only`/`publish`/`download`),
  so newly built-and-uploaded indexes work generally. When the companion is
  genuinely absent and cannot be rebuilt (no source genome), the run now fails
  with a clear "re-download the index" message instead of a raw traceback.

### Added
- **Annotation manager** in Settings → Data Manager: a per-genome
  *Manage annotations (enable / disable)* checklist backed by a persisted
  `.enabled.json` manifest, plus format validation on every uploaded annotation
  BED (≥4 tab columns, integer `start ≤ end`, whitespace-free label, size cap;
  malformed files are rejected with a clear message and nothing is written).
  Enabled tracks are merged on demand into a single cached active annotation and
  applied automatically to every search.

### Changed
- Annotations are now applied automatically from the enabled set rather than
  chosen per search. The annotation dropdown was removed from the search form
  (Step 3 is now just email + job name); the built-in
  ENCODE cCREs (SCREEN) + DHS + GENCODE bundle is enabled by default so
  annotations work out of the box.
- The **Maximum edits** slider is floored at 1 (the on-target / 0-edit hit is
  always reported at any setting), avoiding an empty-result edge case on large
  precomputed indexes.
- Search-submission form: consistent left indentation for the PAM and
  variant-dataset dropdowns and the submit/example buttons.

## [2.2.0] - 2026-08-06

### Added
- Graphical **Settings / Data Manager** page in the web interface: add reference
  genomes (UCSC by assembly name — e.g. the pig `susScr11` — HuggingFace, or a
  direct URL), precomputed indexes (download from HuggingFace or build locally
  from an installed genome + PAM), VCF datasets (HuggingFace or register an
  existing server folder), annotations (BED upload), and nucleases/PAMs (a small
  form). New data lands in the local data folder and is auto-discovered by the
  search form. Long operations run as detached jobs on a dedicated executor with
  live progress, so they never starve the search slots. Mutations are local-mode
  only; publishing an index to the shared HuggingFace repo is maintainer-only.
  `download --what genome` gained `--source {hf,ucsc,url}` (+ `--url`) so the CLI
  and web share one non-human-genome download path.
- Python 3.11 modernization: pipeline fixes for pandas 2.x / matplotlib 3.x and
  a Dash 1.x → 2.x web-app migration, plus a Python-3.11 Docker image built from
  source (CRISPRitz 2.8.1) (#131).
- `assembly-search` subcommand: off-target search on a personal diploid genome
  assembly (two haplotypes, no VCF), reconciled to hg38 via liftOver (#113).
- Reference-index UX: `build-index-only` pre-builds the reusable CRISPRitz
  reference index without running a search, and `complete-search --index-path`
  reuses a prebuilt/staged index library (a missing index is a hard error rather
  than a silent rebuild).
- HuggingFace data distribution: `download` fetches reference data (genome,
  annotations, PAMs, sample IDs, VCFs, precomputed indexes) from a HuggingFace
  dataset repository over its CDN, and `publish-index` uploads a locally built
  index for reuse. Default repo `lucapinello/crisprme-data`, overridable via
  `--hf-repo` / `CRISPRME_HF_REPO`. `setup`/`complete-test` also try HuggingFace
  first and fall back transparently to the original UCSC/EBI/Sanger sources
  (#140, #141).
- `complete-search --max-total-edits N`: cap the total edits (mismatches +
  bulges) per reported alignment; over-cap targets are dropped right after the
  search, shrinking intermediate files and post-analysis time (#107).

### CI
- New `unit tests` workflow: fast, hermetic byte-compile + network-free HF/index
  unit tests on every code PR.
- New `web e2e (playwright)` workflow: builds the py3.11 image, serves the web
  app, and drives Chromium to assert every Dash 2.x page renders (no blank pages
  / JS errors).
- `validate-benchmarks` gained a new-subcommand dispatch + unit-test smoke step.

### Changed
- Clearer failure reporting: when a search fails, CRISPRme now prints *which
  stage* failed (from the per-stage log) and the last lines of the error log,
  instead of only "run failed — see log_error.txt". Makes failures actionable
  for non-expert users.

### Fixed
- Web interface (Dash 2.x) hardening, from a full Playwright stress test of the
  running app:
  - The web server no longer crashes on a from-source install. Dash 2.x's
    `app.run()` lets the `HOST` environment variable override the host argument,
    and the from-source conda env sets `HOST` to a non-bindable compiler build
    triple (`x86_64-conda-linux-gnu`); the server now forces the intended host/
    port so it binds correctly.
  - The **Query Genomic Region** and **Personal Risk Cards** result tabs no
    longer return HTTP 500. Both callbacks type-checked their inputs before the
    "no click yet" guard, so Dash's initial (empty) render raised a `TypeError`;
    the guard now runs first, and Filter/Generate with nothing selected is a
    graceful no-op.
  - Removed the dead cross-origin "skeleton" stylesheet (blocked by browsers on
    every page); the layout already uses the Bootstrap grid.
  - The nuclease dropdown collapses case-variant duplicate PAM files so each
    nuclease is listed once.
- Zero-hit searches now complete cleanly with an empty result instead of
  aborting. A search that finds no off-targets (e.g. a very stringent
  guide/parameter combination) previously failed part-way through post-analysis
  ("off-targets post-analysis (reference) failed", then a cascade through the
  rsID / summary / integration steps, all of which assumed at least one target).
  Added a zero-target guard to the reference SNP post-analysis (mirroring the
  INDELs one), made `remove_n_and_dots.py` tolerate a header-only report, and
  added a high-level short-circuit that emits an empty-but-valid result and exits
  0 when no off-targets are found. Verified end-to-end on ml007 (empty result
  exits 0; a normal with-hits search is unaffected).

### Documentation
- New `docs/DOCKER_QUICKSTART.md` + a README quickstart callout: a few-command,
  no-conda / no-410 GB path to the web interface for non-experts — fast HF data
  download, a prebuilt index, then `web-interface` in the browser, with
  troubleshooting and "install more indexes as needed".
- Data-setup guide: documented what `setup` produces (including the combined
  1000G+HGDP config files), the HuggingFace fast-download path, and a new
  "Prebuild, reuse, and share the reference index" section.
- README: added a from-source install path and a reference-index /
  data-distribution commands section.
- Documented the variant PAM behaviour in `docs/INPUT_FORMATS.md`: PAM *creation*
  (variants that add an off-target) is reported; PAM *disruption* (variants that
  remove a reference PAM for carriers) is a known, intentional gap — with the
  rationale (disruption lowers rather than raises predicted risk and would need
  sample-specific, non-scorable semantics).

## [2.1.13] - 2026-08-04

### Added
- Robust `complete-test` downloads: HTTP retry with linear backoff plus
  checksum-verified resume, so a dropped connection or truncated transfer from a
  slow/flaky host retries (and skips already-verified files) instead of aborting
  a multi-hour run (#136).
- Memory-bounded post-analysis: per-chromosome SNP/indel workers are capped to a
  RAM budget (default 64 GB, overridable via `CRISPRME_MAX_MEM_GB` and
  `CRISPRME_POSTPROC_WORKER_GB`), preventing the peak-RAM spike observed on
  genome-wide 1000G runs (#136).

### Fixed
- Post-analysis worker-count diagnostic is now written to stdout (`log_verbose`)
  instead of stderr. The caller treats a non-empty stderr log as a fatal
  post-analysis failure, so the informational message previously aborted every
  run with a false "post-analysis (snps) failed" even when the analysis
  succeeded (#136).

## [2.1.12] - 2026-08-01

### Added
- Cas9 and Cas12a validation benchmark examples with precomputed brute-force
  ground-truth references and an extensible registry
  (`test/benchmark/benchmarks.json`); `validate-test` compares CRISPRme
  off-targets against them (#116).
- A fast, dependency-free Rust port of the brute-force ground-truth generator
  (`test/benchmark/rust/`) that produces output identical to the Python
  generator (#116).
- `validate-benchmarks` GitHub Actions CI that runs the full
  `complete-test` → `validate-test` round-trip on Linux for every registered
  benchmark (#116, #120).
- Native Apple Silicon (`linux/arm64`) Docker image via a multi-arch `buildx`
  workflow; the multi-arch image is published to Docker Hub on release tags
  (#121).
- Low-memory startup warning (`PostProcess/memory_check.py`) advising Docker
  Desktop users to raise the memory limit when total RAM is below ~32 GB (#121).
- Search-space budget estimator and guard (`PostProcess/search_budget.py`) that
  warns before resource-explosive runs, with a companion analysis in
  `docs/SCALABILITY_ANALYSIS.md` (#118).
- Release tooling: a `release-crisprme` Claude Code skill, `docs/RELEASING.md`,
  this `CHANGELOG.md`, and `scripts/prepare_release.py` (#117); plus docs for the
  fast Rust generator and using the release skill (#122).
- Input-format hardening: `--gene_annotation` is now auto-sorted like
  `--annotation`; clear errors for multi-line PAM files and malformed PAM
  filenames; and a non-fatal warning when a degenerate PAM motif is combined with
  bulges (the CRISPRitz #105 crash, fixed in CRISPRitz 2.7.1) (#125).
- Documentation: `docs/INPUT_FORMATS.md` (PAM/Cas12a/VCF/chromosome/annotation/
  bulge guidance, #124), `docs/ISSUE_AUDIT.md` (a review of all open + closed
  issues, #126), and `docs/ROADMAP.md` (the 2.1.12 → 2.1.13 plan, #128).

### Fixed
- Multiple bugs affecting new VCF dataset processing, concurrent runs, and
  gnomAD handling (#96).
- Guard the CFD PAM-score lookup against non-ATCG PAM bases present in real hg38,
  which previously crashed the run with a `KeyError` (#94, #125).
- Guard the post-analysis intermediate reads against non-UTF-8 bytes
  (`UnicodeDecodeError`) so a stray byte no longer aborts a run (#52, #125).
- `validate-test` now exits non-zero when a benchmark mismatches or the
  `complete-test` output is missing, instead of passing silently (#116).
- `complete-test` downloads 1000 Genomes VCFs over HTTPS instead of FTP,
  unblocking FTP-restricted and CI networks (#116).

### Changed
- Synced the `Dockerfile` `crisprme_version` pin to the released version, which
  had lagged behind `crisprme.py` and the Bioconda recipe (#117).

## [2.1.11] - 2026-07-06

### Fixed
- Consistent `.gz` suffix for compressed annotation files, removing a mismatch
  between file content and file name in the standard and personal-annotation
  pipelines (`crisprme.py`).
- `_check_personal_annotation` now strips a `.gz` suffix before processing so
  downstream steps see the expected filename.
- Removed double-compression of annotation files, preventing corrupted or
  unreadable annotation outputs.

### Changed
- Refactored per-chromosome test genome-directory handling: replaced
  `ensure_hg38_directory` with `_assign_genome_directory_name` (whole-genome
  builds in `<dest>/hg38`, single-chromosome builds in `<dest>/hg38_<chrom>`).
- `download_genome_data` now returns the resolved genome directory path directly.
- Renamed downloaded sample-ID files to include genome/dataset context
  (`hg38_{dataset}.samplesID.txt`) via a centralized mapping.
- Reduced default web-interface example-run parameters (max mismatches 6 → 4,
  DNA bulges 2 → 1, RNA bulges 2 → 1) for a faster example run.

### Added
- New `_write_sg1617_file` helper to generate an `sg1617` guide fixture during
  legacy database setup.
- New guides `docs/crisprme_data_setup_051826.md` (CLI setup/usage) and
  `docs/crisprme_web_interface_user_guide.md` (web interface walkthrough).
- "Setup Legacy Database" section in `README.md`.

### Removed
- Unused `_bgzip_ann_data` helper and stale typing imports/docstrings.

## [2.1.10] - 2026-05-29

### Added
- New `setup` command for automated download/installation of CRISPRme reference
  resources directly from the command line, removing the need for manual
  downloads from the CRISPRme website.

### Changed
- Updated documentation and container configuration to support the new
  installation workflow and improve reproducibility across deployments.

## [2.1.9] - 2026-01-16

### Added
- `validate-test` functionality: validates `complete-test` off-target
  predictions against brute-force ground-truth alignments derived from
  1000 Genomes variant data (PR #92).
- Chromosome-level validation support (single chromosome or genome-wide).

### Changed
- Strengthened the `complete-test` pipeline and refined benchmarking utilities
  for correctness and reproducibility with population-scale variant data.

## [2.1.8] - 2025-12-10

### Fixed
- Targeted fixes and stability improvements across annotation handling,
  off-target search execution, test coverage, and report generation.
- Fixed and updated the `complete-test` workflow to align with the latest
  internal logic and outputs (PR #86).

### Changed
- Updated Docker distribution and testing environment for consistent runtime
  behavior (PR #85).

## [2.1.7] - 2025-03-10

### Added
- Support for exome-based gnomAD VCF files.

### Fixed
- Corrected handling of indels in off-target reporting (previously missing or
  misreported).
- Fixed the visualization of the Personal Card tab in the GUI and website.
- Closed file streams after creating graphical reports to prevent memory issues.

### Changed
- Improved contiguous-target merge logic (always reports the leftmost off-target
  in a cluster).
- Improved error-tracing logic.

## [2.1.6] - 2024-11-27

### Added
- Support for gnomAD v4.1 VCFs, including joint variant files.
- New `complete-test` function for quick single-chromosome and full-genome
  off-target testing.

### Fixed
- Corrected indel handling in off-target reporting to eliminate false positives.
- Fixed the alternative-alignments report to list all possible alignments.
- Resolved Personal Card tab visualization issues in the GUI and website.
- Addressed a memory-overflow issue when merging contiguous targets.

### Changed
- Upgraded the DockerHub image with the latest fixes.

[Unreleased]: https://github.com/pinellolab/crisprme-plus/compare/v2.10.3...HEAD
[2.10.3]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.10.3
[2.10.2]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.10.2
[2.10.1]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.10.1
[2.10.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.10.0
[2.8.1]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.8.1
[2.8.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.8.0
[2.7.10]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.10
[2.7.9]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.9
[2.7.8]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.8
[2.7.7]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.7
[2.7.6]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.6
[2.7.5]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.5
[2.7.4]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.4
[2.7.3]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.3
[2.7.2]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.2
[2.7.1]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.1
[2.7.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.7.0
[2.6.2]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.6.2
[2.6.1]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.6.1
[2.6.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.6.0
[2.5.5]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.5.5
[2.5.4]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.5.4
[2.5.3]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.5.3
[2.5.2]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.5.2
[2.5.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.5.0
[2.4.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.4.0
[2.3.3]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.3.3
[2.3.2]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.3.2
[2.3.1]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.3.1
[2.3.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.3.0
[2.2.0]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.2.0
[2.2.0-alpha.30]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.2.0-alpha.30
[2.1.13]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.13
[2.1.12]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.12
[2.1.11]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.11
[2.1.10]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.10
[2.1.9]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.9
[2.1.8]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.8
[2.1.7]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.7
[2.1.6]: https://github.com/pinellolab/crisprme-plus/releases/tag/v2.1.6
