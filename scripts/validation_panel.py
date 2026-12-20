#!/usr/bin/env python3
"""ONE FILE: the off-targets to validate, and what each one needs.

THE PROBLEM THIS SOLVES. A CRISPRme+ run answers "which off-targets, in whom, on which
haplotype, with what sequence around them, and is the phase real" -- but it answers it
across six artifacts, each keyed differently, several of which a reader does not know
exist. A usability review of the validation workflow put it plainly: the pieces are
individually good and they do not compose into a deliverable. This is the deliverable.

ONE ROW PER (SITE x HAPLOTYPE): the unit you actually test. Not per individual -- that
is the carrier roster, and on a real run it is 27,116 rows for 193 testable things. Not
per molecule -- that is the oligo library. This is the shortlist you cut a panel from,
with every column a bench scientist needs to decide and to order.

IT COMPOSES, IT DOES NOT RECOMPUTE. Every number here is carried from the tool that
owns it, so this file cannot disagree with them:

    --flanks      crisprme.py extract-flanks       REQUIRED. The spine, and the only
                                                   input carrying target_found.
    --scores      scripts/haplotype_scores.py      the score, a never-blank reason
                                                   where there is none, and the
                                                   carrier counts with denominators
    --roster      scripts/carrier_roster.py        the buyable accession, per carrier
    --phase       *.phase_confirmation.tsv (one    Phase: CONFIRMED vs PUTATIVE.
                  per chromosome; pass them all)   On the manuscript runs this is
                                                   909,147 CONFIRMED / 3,181
                                                   PUTATIVE. Before 2.10.2
                                                   observed_haplotypes.tsv's
                                                   own Phase column was NA on
                                                   every row; since 2.10.2 the
                                                   report joins the scan's
                                                   label into it. --phase
                                                   still wins where both are
                                                   given.
    --haplotypes  observed_haplotypes.tsv          AF and the carrier list
    --annotation  extract-flanks --annotate-table  gene, COSMIC, regulatory context
    --library     a stand-in oligo library TSV      the synthesised molecule's
                  keyed on row_id + haplotype      barcode, where one was made

Every optional input is OPTIONAL and the file SAYS which it had. A column from an input
you did not give reads "not-supplied", never a blank and never a zero, because "nobody
carries this" and "you did not tell me who carries this" are different facts and only
one of them is ours to assert.

WHAT IT ADDS, beyond joining: a per-row ``suggested_assay``. A haplotype with a buyable
carrier can be tested by amplicon sequencing on that line; one without can still be
tested by a stand-in assay, which synthesises the sequence instead. That is a routing
decision the inputs make obvious only once they are side by side.

    python3 scripts/validation_panel.py --flanks f.tsv --scores hs.tsv \\
            --roster roster.tsv --haplotypes observed_haplotypes.tsv \\
            --annotation ann.tsv --out panel.tsv
"""

from __future__ import print_function

import argparse
import collections
import csv
import io
import os
import sys

csv.field_size_limit(min(sys.maxsize, 2 ** 31 - 1))

NOT_SUPPLIED = "not-supplied"
NOT_JOINED = "not-joined"


class PanelError(Exception):
    """Refusing, with the reason."""


COLUMNS = [
    # ---- what it is
    "rank", "chrom", "target_start", "target_end", "target_strand", "guide",
    "haplotype", "variants", "n_variants", "max_af",
    # ---- 1. how risky (haplotype_scores)
    "crispr_bulge", "above_threshold", "score_status",
    # ---- 5. is it confirmed
    "phase", "reported_alignment_found",
    # ---- 2. who has it (scores, enriched by the roster)
    "n_carriers", "panel_size", "carrier_frequency",
    "n_homozygous", "n_heterozygous",
    "carrier_panels", "carrier_superpopulations", "example_carriers",
    "has_orderable_carrier", "example_orderable_individuals",
    # ---- 3+4. the sequence (extract-flanks)
    "target_found", "target_sequence", "protospacer_on_strand",
    "flank_len", "bulge_type", "fasta_id",
    # ---- gene context (--annotate-table)
    "gene", "gene_region", "cosmic_cancer_gene", "encode", "dhs",
    # ---- 6. what to do about it
    "suggested_assay", "oligo_barcode",
    # ---- provenance
    "row_id", "notes",
]

# THE REAL NAMES FIRST, read off a 2.10.1 --annotate-table and not from memory: a
# guessed column name is the single most repeated defect in this workflow's history,
# and it fails SILENTLY -- every row reads "none", which looks like an answer. The
# later spellings are accepted too, for tables written by older versions. A name we do
# not recognise reads "none"; a whole input not given reads "not-supplied", which is
# the different fact.
_ANNOT = {
    "gene": ("Annotation_closest_gene_name", "Gene", "gene", "Closest_gene"),
    "gene_region": ("Annotation_gene_region", "Gene_region", "gene_region", "Region"),
    "cosmic_cancer_gene": ("Annotation_COSMIC", "COSMIC_cancer_gene", "COSMIC"),
    "encode": ("Annotation_ENCODE", "ENCODE", "encode"),
    "dhs": ("Annotation_DHS", "DHS", "dhs"),
}
# WHICH PRODUCER OWNS WHICH COLUMN, declared once so a test can check every name
# against the module that writes it. Reading panel_size and carrier_frequency from
# haplotype_scores -- which does not write them -- made two columns that could never
# hold anything but "unknown", and nothing failed: the file looked complete. A name
# this tool reads must appear here, and test_every_column_we_read_is_one_its_producer_
# writes proves each one exists.
FROM_SCORES = (
    "crispr_bulge", "above_threshold", "score_status", "max_af", "n_carriers",
    "carriers_homozygous", "carriers_heterozygous", "carrier_panels",
    "carrier_superpopulations", "row_reported_alignment_found",
)
FROM_SCORES_KEY = ("chrom", "variant_set")
# the roster alone knows the denominator and who can be bought
FROM_ROSTER = ("row_id", "haplotype", "individual", "orderable_accession",
               "n_carriers_at_site", "panel_size", "carrier_frequency")

# every annotation column we might read, for the projection below
_ANNOT_FIELDS = tuple(sorted({n for names in _ANNOT.values() for n in names}
                             | {"flank_row_id", "row_id"}))


def read_tsv(path):
    r"""Header and rows of a results-style TSV.

    TWO HEADER STYLES, both shipped by this pipeline. ``extract-flanks`` and the
    scripts write ``#`` legend lines and then a BARE header; the scan companions
    (``observed_haplotypes.tsv``) write ``#Chromosome\tSite_start\t...`` -- the header
    IS a ``#`` line. Skipping every ``#`` line, which is the obvious reading, silently
    consumes the second kind's header and then mislabels every column by reading its
    first data row as names.

    So: remember the last ``#`` line seen; if a data line arrives before any bare
    header, fall back to that ``#`` line with the ``#`` stripped -- but only when it
    looks like a header (two or more fields, a first field with no spaces), so a prose
    legend is never mistaken for one.

    QUOTE_NONE throughout: a TSV is not a CSV. A double quote in a cell is a double
    quote, and the default dialect joins lines until it closes -- silently dropping
    every row between. Four lines once became two rows that way.
    """
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header, last_hash = None, None
        for row in reader:
            if not row or (len(row) == 1 and not row[0].strip()):
                continue
            if row[0].startswith("#"):
                if header is None:
                    cand = ([row[0].lstrip("#").strip()]
                            + [c.strip() for c in row[1:]])
                    last_hash = (cand if len(cand) >= 2 and cand[0]
                                 and " " not in cand[0] else None)
                continue
            cells = [c.strip() for c in row]
            if header is None:
                if last_hash:
                    header = last_hash          # that '#' line WAS the header...
                else:
                    header = cells              # ...otherwise this bare line is
                    continue                    # and it is not also data
            if len(cells) < len(header):
                raise PanelError(
                    "%s is truncated: a row has %d of %d fields. Rows after the cut "
                    "would read as absent, which is a different fact from a damaged "
                    "file." % (os.path.basename(path), len(cells), len(header)))
            yield dict(zip(header, cells))


def norm_variants(text):
    """An order-independent variant-set key."""
    s = str(text or "").strip()
    if not s or s.upper() in ("NA", "-", "."):
        return ""
    return ",".join(sorted(p.strip() for p in s.split(",") if p.strip()))


def variants_in_span(text, start, end):
    """The variant set narrowed to the target span.

    THE TWO SIDES MEAN DIFFERENT THINGS BY "VARIANTS". extract-flanks writes every
    record in the flank WINDOW, padding included; haplotype_scores writes the variants
    inside the protospacer+PAM ALIGNMENT. Joining the raw sets matched about half of a
    delivered shortlist -- and the misses were not errors, they were rows whose only
    variants sat in the padding. Narrowing to the span makes the two the same
    statement.

    The position is read from the RIGHT (``parts[-3]``): hg38 ships roughly 500
    underscore-bearing contigs, and splitting from the left drops their alleles.
    """
    try:
        lo, hi = int(start), int(end)
    except (TypeError, ValueError):
        return norm_variants(text)
    kept = []
    for tok in str(text or "").split(","):
        tok = tok.strip()
        if not tok or tok.upper() in ("NA", "-", "."):
            continue
        parts = tok.split("_")
        if len(parts) < 4:
            kept.append(tok)
            continue
        try:
            pos = int(parts[-3])
        except ValueError:
            kept.append(tok)
            continue
        if lo <= pos <= hi:
            kept.append(tok)
    return ",".join(sorted(kept))


def first(row, *names):
    """The first of ``names`` this row has a non-empty value for, else ``''``."""
    for n in names:
        v = (row.get(n) or "").strip()
        if v:
            return v
    return ""


def _vkey(chrom, variants):
    """A variant-set index key, or ``""`` when there is no variant set to key on.

    AN EMPTY VARIANT SET IS NOT A KEY, and a tuple like ``("chr1", "")`` is TRUTHY, so
    returning one sailed past ``index_by``'s falsy-key check and created a bucket that
    matched any row whose variant cell was blank, ``NA`` or ``-``. The scored companion
    writes ``variant_set = <variants> or "-"``, so that bucket is routinely populated:
    a flank row whose variants all sit in the WINDOW PADDING -- narrowed to empty,
    which is the common case, not an edge one -- then collected another site's score,
    its above_threshold, its carrier count and another haplotype's phase, on the one
    file a bench scientist cuts a panel from.
    """
    v = norm_variants(variants)
    return (chrom, v) if v else ""


def index_by(path, key_fn, keep=None):
    """``{key: first row}`` from a TSV, keyed by ``key_fn(row)``.

    First wins, not last: these inputs are written risk-ordered, so where a key really
    does repeat, the better row is the earlier one.

    ``keep`` PROJECTS to the columns actually read. The --annotate-table output is the
    whole input table with fifteen columns added -- 344 MB and 90 columns on one real
    guide -- and keeping every cell of it would cost more memory than the rest of this
    tool put together, to read five of them. Rows with a falsy key are dropped: in that
    table most lines were never extracted and carry an empty flank_row_id, and they
    would otherwise all collide on one useless entry.
    """
    out = {}
    if not path:
        return out
    for row in read_tsv(path):
        key = key_fn(row)
        if not key or key in out:
            continue
        out[key] = ({k: row[k] for k in keep if k in row} if keep else row)
    return out


def collapse_roster(path, max_examples):
    """``{(row_id, haplotype): summary}`` from the per-INDIVIDUAL carrier roster.

    The roster is the right primitive and the wrong deliverable: 27,116 rows over 193
    testable haplotypes on a real run. It is collapsed here to one summary per
    haplotype, keyed on ``row_id`` -- the roster leads with it precisely so a reader
    can get back to the flank, the FASTA record and the annotation, and it is an exact
    key, unlike matching variant strings between two tools that mean different things
    by them.

    AND ON THE HAPLOTYPE, because row_id ALONE IS NOT UNIQUE HERE. row_id names the
    INPUT row; extract-flanks emits several lines for it -- the reference flank and one
    per distinct observed haplotype -- so keying on row_id alone hands every one of
    them the same carrier list. On a real guide that attached carriers to 400 of 598
    rows when only 275 bear their target: the reference flank of a site was being
    reported as carried by the people who carry a VARIANT haplotype of it. That is a
    false statement about real named individuals, which is the worst kind this file
    could make.

    Only the ACCESSION needs the roster. The counts come from haplotype_scores, which
    computes them with their denominators; recomputing them here from however many
    roster rows happen to be present is how two files start disagreeing.
    """
    if not path:
        return {}
    acc = {}
    for row in read_tsv(path):
        key = ((row.get("row_id") or "").strip(),
               (row.get("haplotype") or "").strip())
        if not key[0]:
            continue
        a = acc.setdefault(key, {"named": set(), "acc": [], "orderable": False,
                                 "panel_size": "", "carrier_frequency": "",
                                 "n_carriers_at_site": ""})
        for f in ("panel_size", "carrier_frequency", "n_carriers_at_site"):
            if not a[f]:
                a[f] = (row.get(f) or "").strip()
        who = (row.get("individual") or "").strip()
        accession = (row.get("orderable_accession") or "").strip()
        buyable = accession.lower().startswith("yes")
        if buyable:
            a["orderable"] = True
            # THE ACCESSION IS THE INDIVIDUAL'S OWN ID. The roster writes a bare "yes"
            # here on purpose -- it means "this is a 1000G or HGDP accession you can
            # look up", not a catalogue number, because a catalogue mapping kept in
            # the code goes stale and a stale part number is worse than none. So the
            # orderable thing to name is the sample ID itself: NA18566, not "yes".
            if who and who != "withheld" and who not in a["acc"]:
                a["acc"].append(who)
        if who and who != "withheld":
            a["named"].add((not buyable, who))
    out = {}
    for key, a in acc.items():
        # Buyable carriers first, because those are the ones a reader can act on today.
        # This is the EXAMPLE list, never a ranking of people, and n_carriers sits
        # beside it as the true total.
        names = [n for _, n in sorted(a["named"])]
        shown = names[:max_examples]
        more = len(names) - len(shown)
        out[key] = {
            "example_carriers": (",".join(shown)
                                 + ("(+%d more)" % more if more > 0 else ""))
                                or "none-named",
            "has_orderable_carrier": "yes" if a["orderable"] else "no",
            "example_orderable_individuals": (",".join(a["acc"][:max_examples])
                                              or "none"),
            # the denominators, which only the roster computes
            "panel_size": a["panel_size"] or "unknown",
            "carrier_frequency": a["carrier_frequency"] or "unknown",
            "n_carriers_at_site": a["n_carriers_at_site"] or "",
        }
    return out


def load_phase(paths):
    """``{(chrom, variant set): verdict}`` from the phase-confirmation companions.

    THESE ARE PER-CHROMOSOME: a run writes one beside each chromosome's results, so
    this takes a list and you pass them all. Giving only some is not an error -- the
    rows it cannot speak for read "not-joined", which is the honest answer -- but the
    count logged below is how you notice you forgot a file.

    KEYED ON (chrom, variant set), not on position. The companion's own header says to
    join by (Chromosome, Position, Direction, crRNA, DNA[, SNP]), but Position there is
    the site start in the SEARCH's convention and extract-flanks writes 1-based
    inclusive target coordinates -- joining them would be an off-by-one waiting to
    happen, and a silent one. On the manuscript run the variant set alone is already
    unambiguous: 129,888 distinct (chrom, SNP) keys, ZERO of which carry both verdicts.

    Where a key ever does disagree with itself, PUTATIVE wins and says so. If any
    alignment of a haplotype could not be confirmed in cis, this file must not report
    it as confirmed.
    """
    out = {}
    if not paths:
        return out
    for path in paths:
        for row in read_tsv(path):
            verdict = first(row, "Phase_Confirmation", "Phase", "phase")
            if verdict not in ("CONFIRMED", "PUTATIVE"):
                continue
            key = _vkey(first(row, "Chromosome", "chrom"),
                        first(row, "SNP", "variants", "variant_set"))
            if not key:
                continue      # a phase row naming no variant keys nothing
            prev = out.get(key)
            if prev is None:
                out[key] = verdict
            elif prev != verdict:
                out[key] = "PUTATIVE(mixed-across-alignments)"
    return out


def suggested_assay(orderable, target_found, in_library):
    """Which experiment this row can actually support.

    Not a recommendation about which is better -- that is the experimenter's call, and
    it turns on budget, on whether the edit is being made in that very line, and on
    things this file cannot see. It states what each row is ELIGIBLE for, which the
    inputs make obvious only once they are side by side.
    """
    if target_found != "yes":
        return "none(does-not-bear-the-target)"
    routes = []
    if orderable == "yes":
        routes.append("amplicon-on-a-carrier-line")
    elif orderable == NOT_SUPPLIED:
        routes.append("amplicon-if-a-carrier-is-buyable(no-roster-given)")
    routes.append("stand-in-oligo(in-library)" if in_library
                  else "stand-in-oligo(synthesise-it)")
    return " or ".join(routes)


def build(out_path, flanks=None, scores=None, roster=None, haplotypes=None,
          phase=None, annotation=None, library=None, max_examples=3,
          bearing_only=False, log=None):
    """Write the panel. Returns ``(n_rows, n_sites)``."""
    say = log or (lambda m: print(m, file=sys.stderr))
    if not flanks:
        raise PanelError(
            "--flanks is required: it is the only input carrying target_found, the "
            "column that separates an off-target somebody is at RISK from one whose "
            "sequence they merely have. Without it this file would rank things that "
            "cannot be edited.")

    phase_paths = list(phase or [])
    given = [n for n, p in (("scores", scores), ("roster", roster),
                            ("haplotypes", haplotypes),
                            ("phase(%d file(s))" % len(phase_paths), phase_paths),
                            ("annotation", annotation),
                            ("library", library)) if p]
    say("panel: composing from flanks + %s" % (", ".join(given) or "nothing else"))

    score_ix = index_by(scores, lambda r: _vkey(r.get("chrom", ""),
                                               r.get("variant_set", "")))
    hap_ix = index_by(haplotypes,
                      lambda r: _vkey(first(r, "Chromosome", "chrom"),
                                      first(r, "Variant_info_genome", "variants")))
    phase_ix = load_phase(phase_paths)
    if phase_paths:
        say("panel: phase: %d haplotype key(s) from %d file(s)"
            % (len(phase_ix), len(phase_paths)))
    roster_ix = collapse_roster(roster, max_examples)
    annot_ix = index_by(annotation, lambda r: first(r, "flank_row_id", "row_id"),
                        keep=_ANNOT_FIELDS)
    # KEYED ON (row_id, haplotype), the exact key the library already carries -- not
    # on the variant set. A reference flank has NO variants, so every reference row of
    # a chromosome hashed to the same (chrom, "") bucket and matched whichever library
    # member landed there: 432 rows came back "in-library" on a real guide, for a
    # library of 264 members over 275 target-bearing rows. The same shape as the
    # roster bug below; an empty key is not a key.
    lib_ix = index_by(library, lambda r: ((r.get("row_id") or "").strip(),
                                          (r.get("haplotype") or "").strip()))

    rows, sites, hits = [], set(), collections.Counter()
    for rec in read_tsv(flanks):
        found = (rec.get("target_found") or "").strip().lower()
        if bearing_only and found != "yes":
            hits["dropped-not-bearing-the-target"] += 1
            continue
        chrom = rec.get("chrom", "")
        start, end = rec.get("target_start", ""), rec.get("target_end", "")
        row_id = (rec.get("row_id") or "").strip()
        # The span-narrowed set is what the score-side tools mean by "variants"; the
        # raw window set is what this row literally carries. Try the first, then the
        # second, so a tool that happens to agree with the window still joins.
        narrowed = variants_in_span(rec.get("variants", ""), start, end)
        raw = norm_variants(rec.get("variants", ""))

        def pick(ix):
            """A variant-keyed lookup, tried on each NON-EMPTY key in turn.

            Guarding only the both-empty case left the real one open: narrowed empty
            (every variant in the padding) with raw non-empty still looked up
            ``(chrom, "")`` first and took whatever sat in that bucket.
            """
            for key in (narrowed, raw):
                if not key:
                    continue
                got = ix.get((chrom, key))
                if got:
                    return got
            return {}

        srow, hrow = pick(score_ix), pick(hap_ix)
        lrow = lib_ix.get((row_id, rec.get("haplotype", "").strip()), {})
        rrow = roster_ix.get((row_id, rec.get("haplotype", "").strip()), {})
        arow = annot_ix.get(row_id, {})
        # THREE BUCKETS, NOT TWO. A reference flank carries no variants, so a
        # variant-keyed table can never speak for it -- counting those as misses once
        # reported 28% for a join that was really 77% of what could join, and sent me
        # looking for a bug that was not there. The roster and the annotation are
        # keyed on row_id, so every row is joinable against them.
        has_variants = bool(narrowed) or bool(raw)
        try:
            n_car = int(rec.get("n_carriers") or 0)
        except ValueError:
            n_car = 0
        # The roster lists ONE LINE PER CARRYING INDIVIDUAL of a TARGET-BEARING
        # haplotype. So it cannot speak for a row that bears no target (it drops those
        # by design, unless built with --include-non-bearing) nor for one nobody
        # carries -- the reference flank above all. Counting either as a miss made a
        # join that covers what it should look like a 31% failure.
        why_not = {
            "score": "reference-flank" if not has_variants else None,
            "haplotype": "reference-flank" if not has_variants else None,
            "roster": ("does-not-bear-the-target" if found != "yes"
                       else "no-carriers" if n_car < 1 else None),
            "annotation": None,
        }
        for which, path, got in (("score", scores, srow),
                                 ("haplotype", haplotypes, hrow),
                                 ("roster", roster, rrow),
                                 ("annotation", annotation, arow)):
            if not path:
                continue
            if got:
                hits["%s-joined" % which] += 1
            elif why_not[which]:
                hits["%s-not-joinable(%s)" % (which, why_not[which])] += 1
            else:
                hits["%s-missed" % which] += 1

        sites.add((chrom, start, rec.get("target_strand", ""), rec.get("guide", "")))
        orderable = rrow.get("has_orderable_carrier",
                             NOT_SUPPLIED if not roster else NOT_JOINED)

        def from_scores(field, *alts):
            if not scores:
                return NOT_SUPPLIED
            return first(srow, field, *alts) or (NOT_JOINED if not srow else "unknown")

        def ann(field):
            if not annotation:
                return NOT_SUPPLIED
            return first(arow, *_ANNOT[field]) or ("none" if arow else NOT_JOINED)

        # The phase companion first; observed_haplotypes only as a fallback, and only
        # when it actually recorded one -- on the manuscript runs its Phase column is
        # the literal string NA on every row, which reads like a verdict and is not.
        if phase_paths:
            verdict = next((phase_ix.get((chrom, k)) for k in (narrowed, raw)
                             if k and phase_ix.get((chrom, k))), None)
            phase_cell = verdict or NOT_JOINED
            if verdict:
                hits["phase-joined"] += 1
            elif not (narrowed or raw):
                hits["phase-not-joinable(reference-flank)"] += 1
                phase_cell = "n/a(reference-flank-has-no-variants)"
            else:
                hits["phase-missed"] += 1
        elif haplotypes:
            said_phase = first(hrow, "Phase", "phase")
            phase_cell = (said_phase if said_phase.upper() not in ("", "NA", "-", ".")
                          else "not-recorded(source-carries-no-phase)")
            if not hrow:
                phase_cell = NOT_JOINED
        else:
            phase_cell = NOT_SUPPLIED

        rows.append({
            "rank": rec.get("rank", "") or "-",
            "chrom": chrom, "target_start": start, "target_end": end,
            "target_strand": rec.get("target_strand", "") or "-",
            "guide": rec.get("guide", "") or "-",
            "haplotype": rec.get("haplotype", "") or "-",
            "variants": narrowed or "none-inside-the-target",
            "n_variants": str(len([v for v in narrowed.split(",") if v])),
            "max_af": from_scores("max_af"),
            "crispr_bulge": from_scores("crispr_bulge"),
            "above_threshold": from_scores("above_threshold"),
            "score_status": from_scores("score_status"),
            "phase": phase_cell,
            "reported_alignment_found": from_scores("row_reported_alignment_found"),
            "n_carriers": (first(srow, "n_carriers")
                           or rrow.get("n_carriers_at_site", "")
                           or rec.get("n_carriers", "")
                           or (NOT_JOINED if scores else NOT_SUPPLIED)),
            # THE ROSTER OWNS THE DENOMINATORS. haplotype_scores does not write
            # panel_size or carrier_frequency at all, so asking it for them yielded a
            # column that was "unknown" on every row of every run.
            "panel_size": rrow.get("panel_size",
                                   NOT_SUPPLIED if not roster else NOT_JOINED),
            "carrier_frequency": rrow.get(
                "carrier_frequency", NOT_SUPPLIED if not roster else NOT_JOINED),
            "n_homozygous": from_scores("carriers_homozygous"),
            "n_heterozygous": from_scores("carriers_heterozygous"),
            "carrier_panels": from_scores("carrier_panels"),
            "carrier_superpopulations": from_scores("carrier_superpopulations"),
            "example_carriers": rrow.get(
                "example_carriers", NOT_SUPPLIED if not roster else NOT_JOINED),
            "has_orderable_carrier": orderable,
            "example_orderable_individuals": rrow.get(
                "example_orderable_individuals",
                NOT_SUPPLIED if not roster else NOT_JOINED),
            "target_found": found or "unknown",
            "target_sequence": rec.get("target_sequence", "") or "-",
            "protospacer_on_strand": rec.get("protospacer_on_strand", "") or "-",
            "flank_len": rec.get("flank_len", "") or "-",
            "bulge_type": rec.get("bulge_type", "") or "-",
            "fasta_id": rec.get("fasta_id", "") or "-",
            "gene": ann("gene"), "gene_region": ann("gene_region"),
            "cosmic_cancer_gene": ann("cosmic_cancer_gene"),
            "encode": ann("encode"), "dhs": ann("dhs"),
            "suggested_assay": suggested_assay(orderable, found, bool(lrow)),
            "oligo_barcode": (first(lrow, "barcode", "oligo_barcode")
                              or (NOT_SUPPLIED if not library else "not-in-library")),
            "row_id": row_id or "-",
            "notes": rec.get("notes", "") or "-",
        })

    if not rows:
        raise PanelError(
            "%s produced no row. An empty panel reads as 'there is nothing to "
            "validate', which is a claim this file cannot make -- it only knows that "
            "nothing in that file survived.%s"
            % (os.path.basename(flanks),
               " --bearing-only dropped every row: none of them contains the "
               "protospacer+PAM." if bearing_only else ""))

    for k, n in sorted(hits.items()):
        say("panel: %s: %d" % (k, n))
    for which, path in (("score", scores), ("haplotype", haplotypes),
                        ("phase", phase_paths), ("roster", roster)):
        miss = hits.get("%s-missed" % which, 0)
        hit = hits.get("%s-joined" % which, 0)
        na = sum(n for k, n in hits.items()
                 if k.startswith("%s-not-joinable(" % which))
        if not path or not miss:
            continue
        pct = 100.0 * hit / (hit + miss)
        # THE USUAL CAUSE IS NOT AN ERROR, so this does not read like one. Measured on
        # a real guide, against the dataset the search itself used: of 201 unjoined
        # rows that carry variants, 142 (71%) hold variants the search never reports
        # at all -- those haplotypes are not off-targets, which is the most useful
        # thing this file can tell you about them, not a failure to look them up.
        # Only then is it worth suspecting coverage or a file from another run.
        say("panel: note: the %s join matched %d of the %d row(s) it COULD match "
            "(%.0f%%)%s. A missing value reads '%s', never a zero. Most unjoined "
            "rows are EXPECTED: extract-flanks enumerates every haplotype observed "
            "at a site, while %s only holds the ones the search scored, so a "
            "haplotype whose variants put it outside the search's budget is simply "
            "not an off-target. Suspect a problem only if rows whose variants the "
            "search DOES report are missing -- that is a coverage gap -- or if the "
            "two files came from different runs."
            % (which, hit, hit + miss, pct,
               "; %d more row(s) it could not match in principle, and those are not "
               "misses (see the not-joinable counts above)" % na if na else "",
               NOT_JOINED, which))

    # Risk first, then the input's own rank: a panel is cut from the top. A row with no
    # score sorts after every scored one rather than silently leading on a 0.
    def order(r):
        try:
            cb = -float(r["crispr_bulge"])
        except (TypeError, ValueError):
            cb = 1.0
        try:
            rank = int(r["rank"])
        except (TypeError, ValueError):
            rank = 1 << 30
        return (r["target_found"] != "yes", cb, rank, r["chrom"],
                str(r["target_start"]).zfill(12), r["variants"])

    rows.sort(key=order)

    with io.open(out_path, "w", encoding="utf-8", newline="") as out:
        out.write(header_text(flanks, scores, roster, haplotypes, phase_paths,
                              annotation, library, rows, max_examples, bearing_only))
        writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore",
                                quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    say("panel: %d row(s) over %d site(s) -> %s" % (len(rows), len(sites), out_path))
    return len(rows), len(sites)


def header_text(flanks, scores, roster, haplotypes, phase_paths, annotation,
                library, rows, max_examples, bearing_only):
    out = ["# CRISPRme+ VALIDATION PANEL. One row per SITE x HAPLOTYPE -- the unit",
           "# you actually test."]

    def line(t=""):
        out.append(("# " + t).rstrip() if t else "#")

    bearing = sum(1 for r in rows if r["target_found"] == "yes")
    orderable = sum(1 for r in rows if r["has_orderable_carrier"] == "yes")
    line()
    line("COMPOSED, NOT RECOMPUTED. Every number is carried from the tool that owns")
    line("  it, so this file cannot disagree with them:")
    line("    flanks       %s" % os.path.basename(flanks))
    for label, path in (("scores", scores), ("roster", roster),
                        ("haplotypes", haplotypes),
                        ("phase", ("%d phase-confirmation file(s)" % len(phase_paths))
                                  if phase_paths else None),
                        ("annotation", annotation), ("library", library)):
        line("    %-12s %s" % (label, (path if label == "phase"
                                        else os.path.basename(path)) if path
                               else "NOT SUPPLIED -- its columns read '%s'"
                                    % NOT_SUPPLIED))
    line()
    line("  %d row(s); %d bear their target; %d have a buyable carrier.%s"
         % (len(rows), bearing, orderable,
            "  --bearing-only was on." if bearing_only else ""))
    line()
    line("'%s' IS NOT 'no', and '%s' IS NOT 'none'. A column from an input"
         % (NOT_SUPPLIED, NOT_JOINED))
    line("  you did not give says so; one whose input had no matching row says that")
    line("  instead. 'Nobody carries this', 'you did not tell me who carries this'")
    line("  and 'that file did not mention this row' are three different facts and")
    line("  only the first is ours to assert.")
    line()
    line("target_found SEPARATES A RISK FROM A SEQUENCE. A haplotype that does not")
    line("  contain the protospacer+PAM cannot be edited there: its carriers have the")
    line("  sequence, not the risk. Those rows are kept, sorted last, and read")
    line("  suggested_assay=none(does-not-bear-the-target) -- visible rather than")
    line("  vanished. --bearing-only drops them.")
    line()
    line("suggested_assay STATES ELIGIBILITY, NOT A RECOMMENDATION. A haplotype with")
    line("  a buyable carrier can be tested by amplicon sequencing on that line; one")
    line("  without can still be tested by a stand-in assay, which synthesises the")
    line("  sequence and so needs no carrier at all. Which to run is yours: it turns")
    line("  on budget, and on whether the edit is being made in that very line.")
    line()
    line("example_orderable_individuals NAMES THE LINES YOU CAN ACTUALLY GET: the")
    line("  carriers whose sample ID is a 1000G or HGDP accession, which is what a")
    line("  repository is searched by. It is NOT a catalogue part number -- whether a")
    line("  line is in stock is yours to check, and a part number kept in our code")
    line("  would go stale.")
    line()
    line("example_carriers IS AN EXAMPLE, up to %d, orderable ones first;"
         % max_examples)
    line("  n_carriers is the true total beside it, with panel_size as its")
    line("  denominator. ZYGOSITY IS REPORTED, NEVER RANKED: a heterozygous carrier")
    line("  is as usable as a homozygous one -- allele-specific quantification")
    line("  handles it -- so nothing here filters, sorts or warns on it.")
    line()
    line("phase CONFIRMED means the variants were seen in cis on one real phased")
    line("  haplotype; PUTATIVE means the data could not resolve that, so the")
    line("  combination is possible but unwitnessed. Unphased input can only ever")
    line("  give PUTATIVE, and that is a limit of the genotypes, not of the search.")
    line()
    line("ORDERED BY RISK (target-bearing first), then by the input's own rank -- a")
    line("  panel is cut from the top. above_threshold is an OPERATING POINT, not a")
    line("  safe/unsafe line: its interval spans three orders of magnitude. Do not")
    line("  cut on it alone.")
    line()
    line("COORDINATES ARE 1-BASED INCLUSIVE here, as extract-flanks writes them and a")
    line("  genome browser reads them. haplotype_scores' site_start is 0-based; the")
    line("  two differ by exactly one.")
    line()
    line("variants IS NARROWED TO THE TARGET. extract-flanks lists every record in")
    line("  the flank window, padding included; the scoring tools mean the variants")
    line("  inside the protospacer+PAM. This column is the latter, so it says what")
    line("  the score was computed on. 'none-inside-the-target' means the row's")
    line("  variants all sit in the padding -- not that it has none.")
    line()
    line("row_id JOINS BACK to the flanking TSV, its FASTA (via fasta_id), the")
    line("  annotation table and the carrier roster, for anything not carried here.")
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(
        description="One file: the off-targets to validate, and what each one needs.")
    p.add_argument("--flanks", required=True,
                   help="an extract-flanks .tsv. REQUIRED: the spine, and the only "
                        "input carrying target_found, which separates a risk from a "
                        "sequence somebody merely has.")
    p.add_argument("--out", required=True, help="the panel .tsv to write")
    p.add_argument("--scores", default=None,
                   help="scripts/haplotype_scores.py output -- the score, a "
                        "never-blank reason where there is none, and the carrier "
                        "counts with their denominators")
    p.add_argument("--roster", default=None,
                   help="scripts/carrier_roster.py output -- the buyable accession "
                        "per carrier, joined on row_id")
    p.add_argument("--haplotypes", default=None,
                   help="observed_haplotypes.tsv from the run -- AF, the carrier list "
                        "and, since 2.10.2, a populated Phase column. On a run written "
                        "before that its Phase reads NA throughout; --phase reads the "
                        "scan's own companions instead and wins where both are given.")
    p.add_argument("--phase", nargs="+", default=None, metavar="TSV",
                   help="the run's *.phase_confirmation.tsv files -- CONFIRMED vs "
                        "PUTATIVE. There is ONE PER CHROMOSOME: pass them all, e.g. "
                        "--phase <dir>/*.phase_confirmation.tsv")
    p.add_argument("--annotation", default=None,
                   help="extract-flanks --annotate-table output -- gene, COSMIC and "
                        "regulatory context, joined on flank_row_id")
    p.add_argument("--library", default=None,
                   help="a stand-in oligo library TSV, keyed on row_id and "
                        "haplotype -- the synthesised molecule's barcode, where one "
                        "was made. Described by its shape rather than by a producing "
                        "script, so this flag is usable with a library you built "
                        "yourself.")
    p.add_argument("--max-examples", type=int, default=3,
                   help="named carriers per row (default 3). The true count is always "
                        "beside them.")
    p.add_argument("--bearing-only", action="store_true",
                   help="drop haplotypes that do not contain the protospacer+PAM. Off "
                        "by default: they are kept, sorted last, with the reason in "
                        "suggested_assay, rather than vanishing.")
    args = p.parse_args(argv)

    if args.max_examples < 1:
        print("Error: --max-examples must be at least 1; 0 would print an empty "
              "example list that reads as 'nobody carries this'.", file=sys.stderr)
        return 2
    try:
        build(args.out, flanks=args.flanks, scores=args.scores, roster=args.roster,
              haplotypes=args.haplotypes, phase=args.phase,
              annotation=args.annotation,
              library=args.library, max_examples=args.max_examples,
              bearing_only=args.bearing_only)
    except PanelError as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
