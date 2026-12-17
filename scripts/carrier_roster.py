#!/usr/bin/env python3
"""An ORDERABLE REAGENT LIST: which real individuals carry a risk haplotype, per site.

THE QUESTION THIS ANSWERS. Luca, 2026-11-26: "when running with phased genomes we need
to make sure we give lists that are REAL HAPLOTYPES and IDs of individuals from 1000G and
HGDP, since these cell lines are commercially available for testing." A carrier ID is
then something a reader can act on -- buy the line that already carries the haplotype
instead of engineering it.

WHY IT IS NOT A FILTER ON THE REPORT. Three facts, each measured on the delivered
sensitive-tier flanking file (1,258 rows, 2026-11-23), and each one fatal to the obvious
approach:

  * A CARRIER LIST IS NOT A RISK LIST. Only 235 of 1,258 haplotype rows actually BEAR the
    row's protospacer+PAM (``target_found=yes``); 1,013 do not. Of 77,400 carrier
    entries, 42,066 -- 54% -- sit on rows that do NOT bear the target. Anyone buying cell
    lines off an unfiltered carrier column mostly buys the wrong ones. ``target_found``
    exists ONLY in the extract-flanks TSV and in no report-zip artifact, which is why
    this reads that file and not the report.

  * A GLOBAL ROSTER IS THE WHOLE PANEL. Every one of the 4,091 individuals bears at least
    one target-bearing haplotype somewhere. "Who is risky" is not a question with a
    useful answer; "who carries a risk haplotype AT THIS SITE" is. So this is keyed per
    SITE, always, and never aggregated into a league table of people.

  * ZYGOSITY IS REPORTED, NEVER RANKED. Luca, same day: "it is ok to have heterozygous
    carriers, we can do allele specific quantification if needed, this is not a problem,
    we just need to report!" So heterozygous is NOT a degraded case: no preferring
    homozygous lines, no warning, no filter, no sort key. It is stated so the reader can
    plan the quantification. (Measured: 18,909 heterozygous against 8,207 homozygous
    carrier-haplotypes on target-bearing rows -- 30% homozygous, not the 8% an earlier
    note recorded.)

NOT EVERY ID IS ORDERABLE, and the file says which. 60,357 carrier tokens are
1000G-style (NA#####/HG#####), 14,659 are HGDP#####, and 2,384 are neither
(``LP6005441-DNA_*``, ``SS600****``) -- those are unlikely to be purchasable. We list what
OUR panel holds and let the reader check availability: a Coriell mapping would go stale
and is not ours to own (Luca, 2026-11-26: "ok to list what we have in our database then
the user can figure this out").

A DENOMINATOR BESIDE EVERY COUNT. "154 carriers" cannot be told from a near-private
variant without the panel size, and at the other extreme one target-bearing haplotype in
the delivering run is carried by 4,064 of 4,091 individuals -- i.e. the ALT is the major
allele and the REFERENCE is the rarity.

    python3 scripts/carrier_roster.py --flanks <extract-flanks>.tsv --out roster.tsv
    python3 scripts/carrier_roster.py --flanks f.tsv --scores <haplotype_scores>.tsv \
            --results Results/<job> --out roster.tsv

``--scores`` attaches each haplotype's CRISPR-Bulge score from the per-haplotype
companion; ``--results`` supplies the run's ``.sampleID.txt`` so each carrier carries its
population, superpopulation and sex.
"""

from __future__ import print_function

import argparse
import collections
import csv
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.normpath(os.path.join(HERE, "..", "PostProcess"))):
    if _p not in sys.path:
        sys.path.insert(0, _p)

csv.field_size_limit(min(sys.maxsize, 2 ** 31 - 1))


class RosterError(Exception):
    """Refusing, with the reason."""


# Panel classes. The pattern is the evidence; nothing here claims a line is BUYABLE.
_1000G = re.compile(r"^(NA|HG)\d+$")
_HGDP = re.compile(r"^HGDP\d+$", re.I)

PANEL_1000G = "1000G"
PANEL_HGDP = "HGDP"
PANEL_OTHER = "other"

COLUMNS = [
    # THE JOIN KEY BACK TO EVERYTHING ELSE. extract-flanks leads with row_id -- "the
    # input row's 1-based data line number: the join key" -- and its annotation output
    # leads with flank_row_id for the same reason. Dropping it left a reader unable to
    # reach the gene/COSMIC annotation, the flank sequence or the FASTA record from a
    # roster row except through a composite nobody documented.
    "row_id", "rank",
    # the site -- always per site, never a league table of people
    "chrom", "target_start", "target_strand", "guide",
    "haplotype", "variants",
    # the reagent
    "individual", "panel", "orderable_accession",
    "zygosity", "slots",
    "population", "superpopulation", "sex",
    # what makes it a RISK rather than a sequence
    "target_found", "target_sequence", "protospacer_on_strand",
    # the numbers, each with its denominator
    "n_carriers_at_site", "panel_size", "carrier_frequency",
    "samples_with_a_record_here",
    # the score, where a companion was given
    "crispr_bulge", "above_threshold", "score_status", "score_source",
    "notes",
]


def read_table(path):
    """Header and rows of a results-style TSV.

    QUOTE_NONE: a TSV is not a CSV. A double quote in a cell is a double quote, and the
    default dialect joins lines until it closes -- silently dropping every row between.
    PostProcess/extract_flanks.py:310 documents this for these exact tables.
    """
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = None
        for row in reader:
            if not row or (len(row) == 1 and not row[0].strip()):
                continue
            if row[0].startswith("#"):
                continue
            if header is None:
                header = [c.strip() for c in row]
                continue
            if len(row) < len(header):
                raise RosterError(
                    "%s is truncated: a row has %d of %d fields. Rows after the cut "
                    "would read as absent, which is a different fact from a damaged "
                    "file." % (os.path.basename(path), len(row), len(header)))
            yield dict(zip(header, [c.strip() for c in row]))


def panel_of(sample_id):
    """Which panel an accession belongs to -- by its SHAPE, not by a catalogue."""
    s = (sample_id or "").strip()
    if _1000G.match(s):
        return PANEL_1000G
    if _HGDP.match(s):
        return PANEL_HGDP
    return PANEL_OTHER


def parse_carriers(cell):
    """``{sample: {slot, ...}}`` from the ``sample:slot`` column.

    A bare sample with no slot means the source could not say WHICH copy -- an unphased
    or missing genotype on an unresolved line. That is recorded as an unknown slot, never
    as a second copy, because inventing one would turn an unknown into a homozygote.
    """
    out = collections.defaultdict(set)
    for token in (cell or "").split(","):
        token = token.strip()
        if not token or token.upper() in ("NA", "N", "-", ".", "NO_SAMPLES", "NONE"):
            continue
        sample, sep, slot = token.partition(":")
        out[sample.strip()].add(slot.strip() if sep else "")
    return out


def zygosity_of(slots):
    """REPORTED, never ranked. Two distinct known slots is homozygous for this haplotype.

    An unknown slot can never make a homozygote: "the source did not say which copy" and
    "both copies" are different facts, and the file this feeds exists to keep such pairs
    apart.
    """
    known = set(s for s in slots if s != "")
    if len(known) >= 2:
        return "homozygous"
    if known:
        return "heterozygous" if len(slots) == len(known) else "heterozygous(at-least)"
    return "unknown(slot-not-recorded)"


def load_scores(path):
    """``{(chrom, variant_set): row}`` from a per-haplotype companion, or ``{}``.

    Keyed on the variant SET, which is the one key both files express the same way --
    the coordinate does not survive the join, because the companion is written per
    alignment frame and the flanking file per results row.
    """
    if not path:
        return {}
    best = {}
    for row in read_table(path):
        key = (row.get("chrom", ""), _norm_variants(row.get("variant_set", "")))
        if not key[1]:
            continue
        prev = best.get(key)
        # Keep the row carrying a CRISPR-Bulge number; among those, the largest.
        def val(r):
            try:
                return float(r.get("crispr_bulge", "NA"))
            except (TypeError, ValueError):
                return None
        if prev is None or (val(row) is not None
                            and (val(prev) is None or val(row) > val(prev))):
            best[key] = row
    return best


def _variant_pos(token):
    """The 1-based genomic position inside a ``chrom_POS_REF_ALT`` token, or None.

    Taken from the RIGHT: hg38 ships ~500 contigs whose NAME contains the separator
    (chr1_KI270706v1_random), so splitting left-to-right loses the position entirely.
    """
    parts = str(token or "").strip().split("_")
    if len(parts) < 4:
        return None
    try:
        return int(parts[-3])
    except ValueError:
        return None


def _norm_variants(text, span=None):
    """A comparable variant-set key, order-independent.

    ``span`` is ``(start, end)`` 1-based inclusive. THE TWO FILES MEAN DIFFERENT THINGS
    BY "VARIANTS", and that is what broke this join:

      * extract-flanks writes every record in the FLANK WINDOW -- padding included.
      * haplotype_scores writes Variant_info_genome_, the variants INSIDE the
        protospacer+PAM alignment.

    So a flank row whose padding happens to carry a variant can never equal the
    alignment's set. MEASURED on the delivered shortlist at up3+down6 -- NINE bases of
    padding: 49 of 235 target-bearing rows carry a variant outside the target span, and
    only 60 of 120 distinct keys joined at all. The mechanism is monotonic in window
    size, so the --window 200 run the README recommends for primer design would join
    almost nowhere.

    Given a span, the set is intersected to it, which is the alignment's set by
    construction. Without one the raw set is used and the caller is told the join is
    unreliable.
    """
    s = str(text or "").strip()
    if not s or s.upper() in ("NA", "-", "."):
        return ""
    toks = [p.strip() for p in s.split(",") if p.strip()]
    if span is not None:
        lo, hi = span
        kept = []
        for t in toks:
            pos = _variant_pos(t)
            if pos is None or (lo <= pos <= hi):
                kept.append(t)
        toks = kept
    return ",".join(sorted(toks))


def read_panel(results_dir=None, samples_path=None):
    """``({sample: {population, superpopulation, sex}}, where_it_came_from)``.

    TWO WAYS IN, because the run's own copy is not always where the convention says.
    ``<results>/.sampleID.txt`` is the dotfile a run writes for exactly the panel it
    searched, and haplotype_scores.read_ancestry reads the same one. But the delivering
    run keeps its panel at ``DATA/samplesIDs/<name>.samplesID.txt``, outside Results
    entirely, so a roster built from that run had NO denominator and no ancestry at all
    until --samples existed. Returns where it came from so the file can say.
    """
    try:
        from run_records import read_panel_meta
    except ImportError:
        return {}, "run_records not importable"
    tried = []
    for path, how in ((samples_path, "--samples"),
                      (os.path.join(results_dir, ".sampleID.txt")
                       if results_dir else None, "the run's .sampleID.txt")):
        if not path:
            continue
        tried.append(path)
        if not os.path.isfile(path):
            continue
        try:
            got = read_panel_meta([path]) or {}
        except (OSError, ValueError):
            continue
        if got:
            return got, "%s (%s)" % (os.path.basename(path), how)
    return {}, ("none found; looked at %s" % ", ".join(tried) if tried
                else "neither --samples nor --results was given")


def build(flanks, out_path, scores_path=None, results_dir=None, anonymise=False,
          include_non_bearing=False, samples_path=None, log=None):
    """Write the roster. Returns ``(n_rows, n_sites, n_individuals)``."""
    say = log or (lambda m: print(m, file=sys.stderr))

    scores = load_scores(scores_path)
    if scores_path:
        say("carrier-roster: %d scored haplotype(s) from %s"
            % (len(scores), os.path.basename(scores_path)))
    ancestry, panel_from = read_panel(results_dir, samples_path)
    panel_size = len(ancestry)
    say("carrier-roster: ancestry for %s individual(s)"
        % (panel_size if panel_size else "no"))
    if panel_size:
        say("carrier-roster: panel size %d, from %s -- the denominator every count "
            "here is quoted against" % (panel_size, panel_from))
    else:
        say("carrier-roster: WARNING no panel file (%s), so there is NO " % panel_from +
            "panel denominator: carrier_frequency reads unknown rather than quoting a "
            "ratio against the wrong thing. A count of 154 cannot be told from a "
            "near-private variant without it -- nor from an ALT that is the major "
            "allele, which one haplotype of the delivering run is, in 4,064 of 4,091 "
            "individuals.")

    rows_out = []
    join_tried = join_hit = join_nospan = join_noinside = 0
    sites = set()
    individuals = set()
    seen_any = False
    bearing = non_bearing = 0
    panel_sizes = set()

    for rec in read_table(flanks):
        seen_any = True
        found = (rec.get("target_found") or "").strip().lower()
        if found == "yes":
            bearing += 1
        else:
            non_bearing += 1
            if not include_non_bearing:
                # THE WHOLE POINT. 54% of carrier entries on the delivered file sit on
                # rows that do not bear the target: they carry a SEQUENCE, not a RISK.
                continue

        carriers = parse_carriers(rec.get("carriers", ""))
        if not carriers:
            continue
        chrom = rec.get("chrom", "")
        site = (chrom, rec.get("target_start", ""), rec.get("target_strand", ""),
                rec.get("guide", ""))
        sites.add(site)
        variants = rec.get("variants", "")
        # INTERSECTED TO THE TARGET SPAN, so the key means what the scores file means.
        span = None
        try:
            span = (int(rec.get("target_start")), int(rec.get("target_end")))
        except (TypeError, ValueError):
            span = None
        narrowed = _norm_variants(variants, span)
        srow = scores.get((chrom, narrowed)) or {}
        if scores_path:
            join_tried += 1
            if srow:
                join_hit += 1
            elif not narrowed:
                # NOT A FAILURE. Every variant this haplotype carries lies in the
                # PADDING, so the protospacer+PAM alignment saw none of them: it is the
                # reference target on a different genomic background, and there is no
                # per-haplotype score for it to have. Counting these as misses made the
                # rate read 28% when the joinable rows were matching at 77%.
                join_noinside += 1
            elif span is None:
                join_nospan += 1
        # n_samples IS NOT THE PANEL SIZE. extract_flanks documents it as "panel
        # samples with a record in this flank (every other sample reads as the
        # reference here)" -- so carriers/n_samples is a CONDITIONAL frequency among
        # the samples that have a record, which a reader will take for a population
        # frequency. The first version of this used it as the denominator; the real
        # panel size comes from the run's .sampleID.txt, and where that is absent the
        # frequency says unknown rather than quoting the wrong ratio.
        try:
            with_record = int(rec.get("n_samples", "") or 0)
        except ValueError:
            with_record = 0
        if with_record:
            panel_sizes.add(with_record)
        n_here = len(carriers)

        for sample in sorted(carriers):
            individuals.add(sample)
            cls = panel_of(sample)
            meta = ancestry.get(sample) or {}
            rows_out.append({
                "row_id": rec.get("row_id", "") or "-",
                "rank": rec.get("rank", "") or "-",
                "chrom": chrom,
                "target_start": site[1], "target_strand": site[2], "guide": site[3],
                "haplotype": rec.get("haplotype", "") or "-",
                "variants": variants or "-",
                "individual": "withheld" if anonymise else sample,
                "panel": cls,
                # Says what the ACCESSION looks like. Whether a line is in stock is the
                # reader's to check; a catalogue mapping here would go stale.
                "orderable_accession": ("yes" if cls in (PANEL_1000G, PANEL_HGDP)
                                        else "no(not-a-1000G-or-HGDP-accession)"),
                "zygosity": zygosity_of(carriers[sample]),
                "slots": ",".join(sorted(s for s in carriers[sample] if s)) or "-",
                "population": meta.get("population") or "unknown",
                "superpopulation": meta.get("superpopulation") or "unknown",
                "sex": meta.get("sex") or "unknown",
                "target_found": found or "unknown",
                # PLUS STRAND. extract-flanks defines target_sequence as "those
                # bases, plus strand"; on a minus-strand row that is the reverse
                # complement of the protospacer. protospacer_on_strand is the read on
                # the row's OWN strand -- the one an amplicon or qPCR design needs --
                # so both are carried and the header says which is which.
                "target_sequence": rec.get("target_sequence", "") or "-",
                "protospacer_on_strand": rec.get("protospacer_on_strand", "") or "-",
                "n_carriers_at_site": str(n_here),
                "panel_size": (str(panel_size) if panel_size
                               else "unknown(no-sampleID-file)"),
                "carrier_frequency": ("%.4g" % (float(n_here) / panel_size)
                                      if panel_size else "unknown(no-denominator)"),
                "samples_with_a_record_here": str(with_record) if with_record else "0",
                "crispr_bulge": srow.get("crispr_bulge", "NA") if srow else "not-joined",
                "above_threshold": (srow.get("above_threshold", "unknown") if srow
                                    else "unknown(no-scores-file)"),
                "score_status": (srow.get("score_status", "unknown") if srow
                                 else "unknown(no-scores-file)"),
                "score_source": (os.path.basename(scores_path) if srow
                                 else ("no-match-in-scores" if scores_path else "none")),
                "notes": rec.get("notes", "") or "-",
            })

    if not seen_any:
        raise RosterError(
            "%s has a header and no rows. An empty roster reads as 'no individual "
            "carries a risk haplotype', which is a claim; this file cannot make it."
            % flanks)
    if not rows_out:
        raise RosterError(
            "no row of %s both bears its target (target_found=yes) and names a carrier: "
            "%d bearing / %d non-bearing row(s) read. That is 'nothing to order here', "
            "not 'nobody is at risk', and an empty roster would read as the second. "
            "Pass --include-non-bearing to list carriers of the SEQUENCE as well, which "
            "is a different question." % (flanks, bearing, non_bearing))

    say("carrier-roster: %d row(s) bear their target, %d do not (the second carry the "
        "SEQUENCE, not the RISK, and are left out unless --include-non-bearing)"
        % (bearing, non_bearing))
    if panel_sizes:
        say("carrier-roster: samples_with_a_record_here ranges %d..%d across rows -- "
            "that is the count extract-flanks reports per window, NOT the panel size, "
            "and it is written in its own column so neither is mistaken for the other."
            % (min(panel_sizes), max(panel_sizes)))

    if scores_path:
        # A SILENT JOIN FAILURE IS THE WORST OUTCOME HERE: crispr_bulge is the roster's
        # only risk signal, and an empty one reads as "no score" rather than "not
        # joined". It was 50% on the only shortlist this was ever built for, and
        # nothing said so.
        joinable = join_tried - join_noinside
        pct = 100.0 * join_hit / max(joinable, 1)
        say("carrier-roster: score join matched %d of %d JOINABLE row(s) (%.0f%%)"
            % (join_hit, joinable, pct))
        if join_noinside:
            say("carrier-roster: %d further row(s) carry no variant inside the "
                "protospacer+PAM at all -- every record they hold is in the window's "
                "padding, so they are the REFERENCE target on a different genomic "
                "background and no per-haplotype score exists for them. Not a join "
                "failure, and not counted as one." % join_noinside)
        if join_nospan:
            say("carrier-roster: WARNING %d row(s) carry no usable target span, so "
                "their variant set could not be narrowed to the alignment's and the "
                "join for them is unreliable." % join_nospan)
        if joinable and pct < 90.0:
            say("carrier-roster: WARNING %d joinable row(s) found no score (%.0f%% "
                "matched). Two causes, in order of likelihood: (1) the haplotype is "
                "not in the per-haplotype source at all -- the preferred sidecar is "
                "filtered on two of the three alignment axes, so a haplotype ALT only "
                "on fewest_mm+b is absent from it; (2) the scores file was built for a "
                "different run or a narrower --targets list than these flanks. The "
                "window is NOT the cause here: the variant set is already narrowed to "
                "the target span before the key is built."
                % (joinable - join_hit, pct))

    by_panel = collections.Counter(r["panel"] for r in rows_out)
    say("carrier-roster: carriers by panel: %s"
        % ", ".join("%s=%d" % kv for kv in sorted(by_panel.items())))
    if by_panel.get(PANEL_OTHER):
        say("carrier-roster: %d carrier entr(ies) are NOT a 1000G or HGDP accession and "
            "are unlikely to be orderable; orderable_accession says so per row."
            % by_panel[PANEL_OTHER])
    zyg = collections.Counter(r["zygosity"] for r in rows_out)
    say("carrier-roster: zygosity (REPORTED, never ranked or filtered): %s"
        % ", ".join("%s=%d" % kv for kv in sorted(zyg.items())))

    with io.open(out_path, "w", encoding="utf-8", newline="") as out:
        out.write(header_text(flanks, scores_path, bearing, non_bearing, anonymise,
                              include_non_bearing))
        writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore",
                                quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        # ORDERED BY RISK WHERE THERE IS ONE. Sorting alphabetically by chromosome
        # left a file with nothing to cut a panel on: the flanks file carries the input
        # table's rank and this dropped it, and with no --scores the risk column is
        # empty, so nothing in the file could be sorted.
        def _order(r):
            try:
                cb = -float(r["crispr_bulge"])
            except (TypeError, ValueError):
                cb = 1.0            # unscored rows last, never above a measured one
            try:
                rank = int(r["rank"])
            except (TypeError, ValueError):
                rank = 1 << 30
            return (cb, rank, r["chrom"], r["target_start"], r["variants"],
                    r["individual"])
        for r in sorted(rows_out, key=_order):
            writer.writerow(r)

    say("carrier-roster: %d row(s) over %d site(s), %d individual(s) -> %s"
        % (len(rows_out), len(sites), len(individuals), out_path))
    return len(rows_out), len(sites), len(individuals)


def header_text(flanks, scores_path, bearing, non_bearing, anonymise,
                include_non_bearing):
    """The preconditions travel WITH the data.

    Built by appending, not by %-formatting a list of lines: the first version split one
    format string across three entries, so the placeholders never saw their arguments
    and the whole file failed to write on its first real run.
    """
    add = [].append
    out = []
    def line(text):
        out.append(text)
    line("# CRISPRme+ carrier roster. One row per SITE x HAPLOTYPE x INDIVIDUAL.")
    line("#")
    line("# WHAT THIS IS: an orderable reagent list -- which real individuals already")
    line("#   carry a haplotype that BEARS the off-target, so a line can be bought")
    line("#   rather than engineered.")
    line("#   Source: %s" % os.path.basename(flanks))
    line("#   Scores: %s" % (os.path.basename(scores_path) if scores_path
                             else "none given (crispr_bulge reads not-joined)"))
    line("#")
    if include_non_bearing:
        line("# --include-non-bearing IS ON: this file ALSO lists carriers of "
             "haplotypes")
        line("#   that do NOT bear the target. They carry the SEQUENCE, not the RISK --")
        line("#   a different question. target_found says which is which, per row.")
    else:
        line("# ONLY TARGET-BEARING HAPLOTYPES. %d row(s) of the source bear their own"
             % bearing)
        line("#   protospacer+PAM and %d do not. On the delivered file 54%% of carrier"
             % non_bearing)
        line("#   entries sat on NON-bearing rows: those individuals carry the")
        line("#   SEQUENCE, not the RISK, and a list that mixes them sends you to the")
        line("#   wrong lines. --include-non-bearing lists them too.")
    line("#")
    line("# ZYGOSITY IS REPORTED, NEVER RANKED. A heterozygous carrier is as orderable")
    line("#   as a homozygous one -- allele-specific quantification handles it -- so")
    line("#   zygosity is never a filter, a sort key or a warning here. 'homozygous'")
    line("#   means two distinct KNOWN slots; an unknown slot never makes a homozygote,")
    line("#   because 'the source did not say which copy' is not 'both copies'.")
    line("#")
    line("# NOT EVERY ID IS ORDERABLE. panel says 1000G / HGDP / other by the SHAPE of")
    line("#   the accession; orderable_accession says whether it looks purchasable at")
    line("#   all. Neither claims a line is IN STOCK -- we list what our panel holds")
    line("#   and you check availability. A catalogue mapping here would go stale.")
    line("#")
    line("# A DENOMINATOR BESIDE EVERY COUNT, AND THE RIGHT ONE. n_carriers_at_site")
    line("#   is for THIS site and haplotype; panel_size is the run's OWN panel, read")
    line("#   from its .sampleID.txt; carrier_frequency is the ratio of the two.")
    line("#   samples_with_a_record_here is a DIFFERENT number -- extract-flanks'")
    line("#   n_samples, the panel samples carrying any record in that window -- and")
    line("#   it has its own column because dividing by it gives a conditional")
    line("#   frequency a reader would take for a population one.")
    line("#   A count without its denominator cannot be told from a near-private")
    line("#   variant -- nor from an ALT that is the major allele, which one")
    line("#   haplotype of the delivering run is, in 4,064 of 4,091 individuals.")
    line("#")
    line("# COORDINATES ARE 1-BASED HERE, AND 0-BASED NEXT DOOR. target_start/")
    line("#   target_end come from extract-flanks and are 1-BASED inclusive, as a")
    line("#   genome browser reads them. The per-haplotype companion's site_start is")
    line("#   the results table's own 0-BASED Start_coordinate. The two differ by")
    line("#   exactly one on every row, so a primer ordered off the wrong one is off")
    line("#   by a base.")
    line("#")
    line("# target_sequence IS THE PLUS STRAND. On a minus-strand row that is the")
    line("#   reverse complement of the protospacer. protospacer_on_strand is the read")
    line("#   on the row's OWN strand -- the one an amplicon or allele-specific assay")
    line("#   needs.")
    line("#")
    line("# ABOUT above_threshold AND crispr_bulge, which come from the per-haplotype")
    line("#   companion and carry ITS caveats, not this file's:")
    line("#     The threshold is the CRISPR-Bulge SENSITIVE OPERATING POINT, 1.9e-4 at")
    line("#     95% recall. It is an operating point, NOT a safe/unsafe line: its")
    line("#     guide-cluster bootstrap CI spans [5.8e-06, 3.1e-03] -- three orders of")
    line("#     magnitude. Do not cut a panel on it alone.")
    line("#     yes / no          measured, at-or-above / below the operating point")
    line("#     unknown           NOT measured: that frame carries no CRISPR-Bulge")
    line("#     unknown(model-refused)")
    line("#                       the model reached it and DECLINED it -- a different")
    line("#                       fact from never measured")
    line("#     unknown(not-computed-for-this-pam)")
    line("#                       no score was computed for this RUN at all: the")
    line("#                       pipeline scores only a 20 nt guide with a 3 nt")
    line("#                       3-prime PAM, and 11 of the 17 shipped PAM files are")
    line("#                       not that -- every Cas12a and SaCas9 among them")
    line("#     not-joined        no --scores file was given")
    line("#")
    line("# THE SCORE JOIN HAS A PRECONDITION. extract-flanks writes every variant in")
    line("#   the WINDOW; the companion writes the variants inside the ALIGNMENT. This")
    line("#   file narrows the first to the target span so the two can meet, but a wide")
    line("#   window still puts records in the padding that the alignment never saw.")
    line("#   Cut the flanks at --upstream 0 --downstream 0 for the roster and keep a")
    line("#   wide one for primers; the run prints the join's hit rate either way.")
    line("#")
    line("# PER SITE, NEVER A LEAGUE TABLE. Every individual of a 4,091-sample panel")
    line("#   bears at least one target-bearing haplotype somewhere, so 'who is risky'")
    line("#   has no useful answer. Group by site; do not aggregate over people.")
    if anonymise:
        line("#")
        line("# --anonymise: every individual reads 'withheld'. The counts, panels and")
        line("#   zygosity are still real; no identity is in this file.")
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(
        description="An orderable reagent list: which individuals carry a risk "
                    "haplotype, per site.")
    p.add_argument("--flanks", required=True,
                   help="an extract-flanks TSV. Required, and not interchangeable with "
                        "a report artifact: target_found and the sample:slot zygosity "
                        "exist only there.")
    p.add_argument("--out", required=True, help="the .tsv to write")
    p.add_argument("--scores", default=None,
                   help="a scripts/haplotype_scores.py companion, to attach each "
                        "haplotype's CRISPR-Bulge score. Joined on the variant SET.")
    p.add_argument("--results", default=None,
                   help="the run's Results/<job> folder, for the .sampleID.txt that "
                        "gives each carrier its population, superpopulation and sex, "
                        "and the panel size every count is quoted against.")
    p.add_argument("--samples", default=None,
                   help="a samplesID file, where the run keeps it outside Results -- "
                        "the delivering run has it at DATA/samplesIDs/*.samplesID.txt, "
                        "so --results alone finds nothing there.")
    p.add_argument("--anonymise", "--anonymize", action="store_true", dest="anonymise",
                   help="write 'withheld' for every individual; counts, panels and "
                        "zygosity stay real.")
    p.add_argument("--include-non-bearing", action="store_true",
                   help="ALSO list carriers of haplotypes that do NOT bear the target. "
                        "They carry the sequence, not the risk -- a different question, "
                        "and 54%% of carrier entries on the delivered file.")
    args = p.parse_args(argv)

    try:
        build(args.flanks, args.out, scores_path=args.scores,
              results_dir=args.results, anonymise=args.anonymise,
              include_non_bearing=args.include_non_bearing,
              samples_path=args.samples)
    except RosterError as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
