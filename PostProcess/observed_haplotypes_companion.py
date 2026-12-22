"""ADDITIVE observed-haplotypes companion writer (CRISPRme+).

Surfaces, per OFF-TARGET SITE that carries >=2 distinct observed variant
haplotypes, EVERY such haplotype with its variant set, BOTH scores (CFD +
CRISPR-Bulge), its carriers, allele frequency, and phase. This is the per-sample
counterpart to the single per-cluster REPRESENTATIVE the ``integrated_results``
best-merge collapses: a site can be reached by several distinct genotype
combinations (haplotypes), each a separate experimental liability, but the
best-merge keeps only the highest-scoring one on each axis. The companion lists
them all so a reviewer sees the full set of observed-haplotype off-targets a site
contributes.

WHY A COMPANION FILE (not a new best-merge column): identical reasoning to the
other co-occurrence companions -- the finalized ``final_line`` addresses its
Reference / score-sentinel tail by NEGATIVE index in the CFD / CRISPR-Bulge
scorers, so appending a trailing column silently corrupts every variant row's
score, and the positional/name-list downstream consumers would desync or drop it.

DUAL-SCORE DESIGN: the report ships both a CFD-ranked and a CRISPR-Bulge-ranked
view, so every row carries BOTH scores. A haplotype that is the per-cluster CFD
representative supplies the CFD score; the same or a different haplotype that is
the per-cluster CRISPR-Bulge representative supplies the CRISPR-Bulge score; when
one axis never named a given haplotype its score reads "NA".

PHASE: ``integrated_results`` carries no phase column, so Phase is reported as
"NA" here (a follow-up may join a phase source; this writer never fabricates it).

GATE: the caller only records rows for a site with >=2 DISTINCT variant
haplotypes, and only writes the file when the row list is non-empty -- so a
single-haplotype or reference-only run writes NOTHING (byte-identical). Any error
is caught by the caller.

STDLIB ONLY.
"""

from __future__ import annotations

# the stated reason a row carries no verdict, rank or status: the scored companion
# was not built for this run at all.
NOT_SCORED = "not-scored"

# ... as distinct from: the scored companion WAS built and simply holds no row for
# this haplotype. The two were one value, and on a real run 22 rows read "not-scored"
# while DISPLAYING a CRISPR-Bulge number -- the number comes from the search's own
# table, the verdict from the scorer's, and only the latter was missing. True by the
# old value's definition, but a status denying a score that is printed on the same row
# is the exact contradiction this release spent its time removing. Callers that only
# test `== "scored"` are unaffected; both values remain non-"scored" and non-blank.
NOT_IN_SCORED_COMPANION = "not-in-scored-companion"

# ... and: the scorer could not speak for this haplotype, but the SEARCH's own table
# gives it a CRISPR-Bulge score, so the operating point was applied to that number
# here instead of joined from the scorer. Introduced because the alternative was an
# UNDER-CALL: 15 rows of a real run displayed a score at or above the point while
# above_threshold read "unknown" or "not-in-scored-companion", and this release tells
# readers to trust the flag over the score. The threshold is not reimplemented -- it
# comes from cb_operating_point.sensitive_threshold(), the one source the scorer uses
# too -- but the PROVENANCE differs, and a regulatory reader is entitled to know which
# rows were decided here.
DERIVED_FROM_SEARCH_SCORE = "derived-from-search-score"

COMPANION_HEADER = (
    "#Chromosome\tSite_start\tStrand\tSpacer+PAM\tVariant_info_genome\t"
    # TWO alignments, one per scorer: the CFD column is the alignment the CFD score
    # was computed on, the CRISPR-Bulge one its own. They are the same string on most
    # rows and differ where the two aligners place the haplotype differently, which is
    # exactly when a reader needs to know which number goes with which alignment.
    "Aligned_protospacer+PAM\tAligned_protospacer+PAM_CRISPR_Bulge\trsIDs\t"
    "Mismatches\tBulges\tBulge_type\tCFD\tCRISPR_Bulge\tOrigin\tAF\tPhase\t"
    "N_carriers\tCarriers\t"
    # carried from scripts/haplotype_scores.py, never recomputed here: the verdict,
    # its never-blank reason, and the haplotype's rank within its own site
    "above_threshold\tscore_status\trank_in_site_by_score\trank_score_axis"
)


def _cell(rec, key, default):
    """``rec[key]`` as text, falling back to ``default`` when it is missing OR empty.

    The header block promises a stated reason in every cell and never a blank, and a
    plain ``dict.get`` keeps that promise only for a MISSING key: one present with ""
    (or None) would write an empty cell under a header that says there are none.
    """
    val = rec.get(key, default)
    if val is None or str(val).strip() == "":
        return str(default)
    return str(val)


def write_companion(out_path, rows):
    """Write the observed-haplotypes companion TSV.

    Args:
      out_path: destination path (``observed_haplotypes.tsv``).
      rows: list of dicts with keys Chromosome, Site_start, Strand, Spacer+PAM,
        Variant_info_genome, Aligned_protospacer+PAM,
        Aligned_protospacer+PAM_CRISPR_Bulge, rsIDs, Mismatches, Bulges,
        Bulge_type, CFD, CRISPR_Bulge, Origin, AF, Phase, N_carriers, Carriers,
        above_threshold, score_status, rank_in_site_by_score, rank_score_axis.
        A row missing any of the last four gets a stated reason, never a blank.

        The two alignment columns are one per scorer: ``Aligned_protospacer+PAM``
        is the alignment CFD was computed on, ``..._CRISPR_Bulge`` the one the
        CRISPR-Bulge score was. They differ on about 40% of the rows carrying both
        scores, and ``..._CRISPR_Bulge`` reads NA for a haplotype that axis never
        named rather than repeating the other alignment.

        EVERY cell is non-empty. A key present with an empty value falls back to
        its default exactly as a missing key does: the header block promises a
        reason rather than a blank, and ``dict.get`` alone would not keep that
        promise for a key whose value is "".

    Returns the number of data rows written.
    """
    with open(out_path, "w") as fh:
        fh.write(
            "# CRISPRme+ observed-haplotypes companion. One row per DISTINCT observed\n"
            "# variant haplotype at an off-target SITE -- including a site that has\n"
            "# only one: a lone haplotype is less interesting to COMPARE, not less real.\n"
            "# These are the per-sample haplotypes the per-cluster representative in\n"
            "# integrated_results collapses; each row carries BOTH scores so it serves\n"
            "# the CFD-ranked AND the CRISPR-Bulge-ranked report views.\n"
            "#   CFD / CRISPR_Bulge = score from whichever axis named this haplotype (NA if none).\n"
            "#   Origin             = always 'alt' (reference sites are not variant haplotypes).\n"
            "#   AF                 = ALTERNATE-allele frequency, ONE PER VARIANT,\n"
            "#                comma-joined in the SAME ORDER as Variant_info_genome\n"
            "#                (NA if unknown). NOT the same shape as the AF column of\n"
            "#                the curated downloads, which is a single number: the\n"
            "#                MINIMUM of these, a conservative upper bound on how often\n"
            "#                the whole haplotype occurs. Minor-allele frequency is\n"
            "#                1 - AF wherever AF > 0.5.\n"
            "#   Phase              = the scan's own cis-phase verdict for this haplotype.\n"
            "#     CONFIRMED  a real phased same-phase-set cis haplotype.\n"
            "#     PUTATIVE   >=1 carrier unphased, cross-phase-set, or PS-absent: the\n"
            "#                haplotype is flagged phase-unconfirmed, never dropped.\n"
            "#     not-recorded              the run wrote a phase companion and it does\n"
            "#                not name this row.\n"
            "#     not-computed-on-this-path the run wrote no phase companion at all (an\n"
            "#                older build, a reference-only search, or a path where the\n"
            "#                dict-less branch never ran). NOT the same as PUTATIVE, and\n"
            "#                not a statement that the haplotype is unphased.\n"
            "#   N_carriers/Carriers = observed carrier count + sample list (0/NA if none).\n"
            "#   Mismatches/Bulges  = the CFD ALIGNMENT's, the one in\n"
            "#                Aligned_protospacer+PAM. The CRISPR-Bulge alignment is the\n"
            "#                column after it and is NOT described by these two: read its\n"
            "#                own counts off it (lowercase = mismatch, '-' = a gap\n"
            "#                column). On a real run they differ on 40% (bulges) and 20%\n"
            "#                (mismatches) of the rows carrying both.\n"
            "#                SO Bulges=2 BESIDE A CRISPR_Bulge SCORE IS NOT A\n"
            "#                CONTRADICTION: the 2 belongs to the CFD alignment, and the\n"
            "#                scored one never has more than one gap column -- the model\n"
            "#                refuses more, so it is 0 or 1 and nothing else.\n"
            "#   score_status       = where the verdict beside it came from.\n"
            "#     scored                    joined from the scorer, which measured it.\n"
            "#     derived-from-search-score the scorer could not speak for this\n"
            "#                haplotype, so the operating point was applied HERE to the\n"
            "#                CRISPR_Bulge score shown on this row. Same threshold, same\n"
            "#                source (cb_operating_point); different provenance.\n"
            "#     not-scored                no scored companion was built for this run.\n"
            "#     not-in-scored-companion   one WAS built, holds no row for this\n"
            "#                haplotype, and the row carries no score to decide from\n"
            "#                either. The CFD / CRISPR_Bulge columns can still carry a\n"
            "#                number on such a row: those come from the search's own\n"
            "#                table, the verdict from the scorer's.\n"
        )
        fh.write(COMPANION_HEADER + "\n")
        n = 0
        for rec in rows:
            fh.write(
                "\t".join((
                    _cell(rec, "Chromosome", "."),
                    _cell(rec, "Site_start", "."),
                    _cell(rec, "Strand", "."),
                    _cell(rec, "Spacer+PAM", "."),
                    _cell(rec, "Variant_info_genome", "."),
                    _cell(rec, "Aligned_protospacer+PAM", "NA"),
                    _cell(rec, "Aligned_protospacer+PAM_CRISPR_Bulge", "NA"),
                    _cell(rec, "rsIDs", "NA"),
                    _cell(rec, "Mismatches", "NA"),
                    _cell(rec, "Bulges", "NA"),
                    _cell(rec, "Bulge_type", "NA"),
                    _cell(rec, "CFD", "NA"),
                    _cell(rec, "CRISPR_Bulge", "NA"),
                    _cell(rec, "Origin", "alt"),
                    _cell(rec, "AF", "NA"),
                    _cell(rec, "Phase", "NA"),
                    _cell(rec, "N_carriers", "0"),
                    _cell(rec, "Carriers", "NA"),
                    # NEVER A BLANK. A row the scored companion could not speak for
                    # says so; an empty cell would read as "no" to a spreadsheet and
                    # as "zero" to a filter.
                    str(rec.get("above_threshold") or NOT_SCORED),
                    str(rec.get("score_status") or NOT_SCORED),
                    str(rec.get("rank_in_site_by_score") or NOT_SCORED),
                    str(rec.get("rank_score_axis") or NOT_SCORED),
                )) + "\n"
            )
            n += 1
    return n
