#!/usr/bin/env python3
"""A synthesis-ready OLIGO LIBRARY for a stand-in off-target assay.

WHAT THIS CLASS OF ASSAY NEEDS. A stand-in assay does not amplify the genome: it
SYNTHESISES each candidate off-target as a short oligo, puts the whole set into cells,
edits, and sequences the pool. ABSOLVE-seq and ONE-seq both work this way, and the
consequence that matters is the same for all of them -- a haplotype NOBODY CARRIES is
as testable as one a cell line already has, which is the half of the validation problem
a carrier roster cannot reach.

So the deliverable is an oligo pool, and what differs between assays is only its SHAPE:
how much genomic context sits around the protospacer, what adapters flank it, where the
UMI and the per-candidate barcode sit, and which restriction sites the cloning strategy
forbids. None of that is biology this tool computes; all of it is configuration, and it
is configuration a wet-lab protocol owns rather than us.

PRESETS, NOT HARD-CODING. ``--preset absolve-seq`` carries the values from Lin et al.
(bioRxiv 2024, doi:10.1101/2024.07.24.605019), each cited at its definition in PRESETS.
``--preset generic`` carries none and expects you to supply them. Every individual value
is also its own flag, so an assay with no preset is a normal invocation rather than a
code change -- and adding a preset is one dict entry. Only designs actually read are in
there: an unverified number in that table would be indistinguishable from a checked one.

THE GEOMETRY IS OFTEN ALREADY YOURS. ABSOLVE-seq's oligo is 32 nt: 3 nt upstream of the
protospacer, the 20 nt protospacer, the 3 nt PAM, 6 nt downstream. ``extract-flanks``
defaults to exactly that (DEFAULT_UPSTREAM = 3, DEFAULT_DOWNSTREAM = 6; the README calls
it "3 + 23 + 6"). An assay wanting more context is a WIDER extract-flanks window, not a
different tool: this reads whatever that run produced and assembles the library around
it.

    python3 scripts/oligo_library.py --flanks run_flanks.tsv --fasta run_flanks.fa \
            --preset absolve-seq --out library.tsv

Add ``--scores`` to rank and cut by CRISPR-Bulge, and ``--roster`` to mark which
candidates ALSO have a buyable carrier, so work can be split between a stand-in assay
and amplicon sequencing on a real line.
"""

from __future__ import print_function

import argparse
import collections
import csv
import io
import os
import re
import sys

csv.field_size_limit(min(sys.maxsize, 2 ** 31 - 1))


class LibraryError(Exception):
    """Refusing, with the reason."""


# ---------------------------------------------------------------------------
# PRESETS. One entry per assay whose design has actually been read. Adding another is a
# dict entry, not a code change -- and an assay with no preset still works today
# through the individual flags, which is why "generic" exists and is empty.
#
# Every value is cited where it comes from. A number nobody has checked does not belong
# here: in a dict it would be indistinguishable from one that was verified.

PRESETS = {
    "absolve-seq": {
        "description": "Lin et al. 2024, doi:10.1101/2024.07.24.605019",
        # Results: "These 32 nt integrants" = 3 upstream + 20 protospacer + 3 PAM + 6.
        "integrant_length": 32,
        # Methods: the forward oligo's 5' handle, the UMI, then its fixed 3' segment.
        "five_prime": "CTACACGACGCTCTTCCGATCT",
        "umi_length": 16,
        "forward_tail": "CCAACCTCATAGAACACTCATCC",
        # Methods: the reverse oligo's handle and fixed tail.
        "reverse_head": "AGACGTGTGCTCTTCCGATCT",
        "reverse_tail": "GGATGAGTGTTCTATGAGGTTGG",
        # The TARGET BARCODE (tBC), PAM-distal in the reverse oligo. The paper's is
        # 9 nt; the lab raised it to 14 for this use (van Bauer, Slack 2026-12-21:
        # "Let's extend the tBC length to 14 nt"). The reason is capacity, not taste:
        # at 9 nt there are only ~134 barcodes at Hamming >= 5 and ~2-3k at Hamming
        # >= 3 once GC and homopolymer filters apply, which cannot carry the 10k-100k
        # pools this is for (Lin, same thread).
        "barcode_length": 14,
        # CLONING IS BsmBI TYPE IIS GOLDEN GATE, not Gibson (van Bauer, 2026-12-21 --
        # our earlier reading of the paper had this wrong). So BsmBI is the site a
        # generated barcode must never contain, on EITHER strand: GAGACG is CGTCTC
        # read from the other side and cuts just the same.
        #
        # The BsmBI recognition sites and the 4 nt cloning overhangs are added by the
        # OUTER PCR PRIMERS and must NOT be built into the ordered oligos (van Bauer:
        # "we do NOT need to build them into these oligos", as Supp. Fig. 1) -- which
        # is why the oligos this writes end exactly at the handles below.
        #
        # XhoI IS DELIBERATELY ABSENT. We had carried it from Supplementary Figure 1
        # on our own guess; van Bauer (2026-12-22) settled it: "we can keep XhoI sites
        # in the tBC but wish to avoid PacI (TTAATTAA) and AsiSI (GCGATCGC)". So XhoI
        # is allowed -- forbidding it would only have thrown away usable barcodes --
        # and the two he named are forbidden instead, on either strand like BsmBI.
        # (PacI and AsiSI are both palindromes, so each is its own reverse complement;
        # _hits_site checks both strands regardless, which costs nothing and means a
        # non-palindromic site added later is handled without a second entry.)
        "avoid": {"BsmBI": "CGTCTC", "BsmBI_rc": "GAGACG",
                  "PacI": "TTAATTAA", "AsiSI": "GCGATCGC"},
        # tBC quality, as asked for (Lin, 2026-12-21): balanced GC, homopolymer runs
        # no longer than 2, and maximised pairwise Hamming distance.
        #
        # 5, NOT 3: van Bauer chose "Hamming >= 5 at 14 nt" (2026-12-22), which is
        # TWO-error correcting -- a tBC read with up to 2 substitutions still resolves
        # to exactly one member. 3 would correct only one. This is the constraint that
        # made the barcode 14 nt rather than the paper's 9 in the first place.
        "min_distance": 5,
        "gc_lo": 0.40,
        "gc_hi": 0.60,
        "max_homopolymer": 2,
    },
    "absolve-seq-pe": {
        # SAME ASSAY, LONGER INTEGRANT. Everything the molecule is made of -- the
        # handles, the UMI, the 14 nt tBC, the forbidden sites, the Hamming floor -- is
        # absolve-seq's, and is inherited below. The ONE number that differs is the
        # integrant, because prime editing needs what the pegRNA's reverse transcriptase
        # template copies, and that reaches further 3' of the PAM than any nuclease
        # window does.
        #
        # van Bauer, 2026-12-29: the SBDS c.258+2T>C pegRNA has a 10 nt RTT homology arm,
        # so the downstream flank is 13 -- the arm plus 3 nt of spare genomic sequence.
        # 3 + 20 + 3 + 13 = 39, seven longer than the nuclease geometry's 32. The
        # matching extract-flanks window is the `prime-editing` preset in
        # PostProcess/flank_presets.conf; cut the flanks with that and build with this.
        #
        # THE ARM LENGTH IS THE pegRNA'S, NOT THE SITE'S, so 39 is this panel's number
        # and not a universal one. A longer arm needs a longer window and a longer
        # --integrant-length, and nothing here can check that for you.
        #
        # It also pushes the ordered oligo up by 7: a 39-mer gives 97 nt and a 43-mer --
        # which an insertion at the site produces -- gives 101, past the 100 nt ceiling
        # this pool's spec sets. oligo_library_check's J2 names any oligo over it rather
        # than dropping or truncating it; that is a decision for the synthesis vendor.
        "description": "ABSOLVE-seq for PRIME EDITING: Lin et al. 2024 "
                       "(doi:10.1101/2024.07.24.605019) with a 13 nt downstream flank "
                       "for the RTT homology arm (van Bauer, 2026-12-29)",
        "integrant_length": 39,
        "five_prime": "CTACACGACGCTCTTCCGATCT",
        "umi_length": 16,
        "forward_tail": "CCAACCTCATAGAACACTCATCC",
        "reverse_head": "AGACGTGTGCTCTTCCGATCT",
        "reverse_tail": "GGATGAGTGTTCTATGAGGTTGG",
        "barcode_length": 14,
        "avoid": {"BsmBI": "CGTCTC", "BsmBI_rc": "GAGACG",
                  "PacI": "TTAATTAA", "AsiSI": "GCGATCGC"},
        "min_distance": 5,
        "gc_lo": 0.40,
        "gc_hi": 0.60,
        "max_homopolymer": 2,
    },
    "generic": {
        "description": "no assay assumptions; supply the shape through the flags",
        "integrant_length": 0,
        "five_prime": "",
        "umi_length": 0,
        "forward_tail": "",
        "reverse_head": "",
        "reverse_tail": "",
        "barcode_length": 14,
        "avoid": {},
        "min_distance": 5,
        "gc_lo": 0.40,
        "gc_hi": 0.60,
        "max_homopolymer": 2,
    },
}

DEFAULT_PRESET = "absolve-seq"

# ONE definition of each value: the module constants come FROM the default preset, so
# the two cannot drift apart.
_P = PRESETS[DEFAULT_PRESET]
DEFAULT_FIVE_PRIME = _P["five_prime"]
DEFAULT_UMI_LENGTH = _P["umi_length"]
DEFAULT_FORWARD_TAIL = _P["forward_tail"]
DEFAULT_REVERSE_HEAD = _P["reverse_head"]
DEFAULT_REVERSE_TAIL = _P["reverse_tail"]
DEFAULT_BARCODE_LENGTH = _P["barcode_length"]
DEFAULT_INTEGRANT_LENGTH = _P["integrant_length"]
# The protospacer + PAM the nominal geometry assumes: 20 + 3. It is what turns a window
# (3 nt upstream, N beyond the PAM) into an integrant length, and the only way to check a
# flanks file's recorded window against the length a preset declares.
DEFAULT_SPACER_PAM = 23
DEFAULT_AVOID = dict(_P["avoid"])
DEFAULT_MIN_DISTANCE = _P["min_distance"]
DEFAULT_GC_LO = _P["gc_lo"]
DEFAULT_GC_HI = _P["gc_hi"]
DEFAULT_MAX_HOMOPOLYMER = _P["max_homopolymer"]

# A reference counterpart earns its place only when the REFERENCE alignment is itself
# nominated (van Bauer, Slack 2026-12-21). The number is the operating point the rest
# of the pipeline nominates on; it gates ONLY reference members, and never the
# on-target, which is a control and belongs in the pool whatever it scores.
DEFAULT_REF_MIN_SCORE = 0.0002


_DNA = re.compile(r"^[ACGTN]+$")

COLUMNS = [
    "candidate_id", "allele", "barcode",
    "integrant", "integrant_length", "pad_added",
    "forward_oligo", "reverse_oligo",
    "chrom", "target_start", "target_strand", "guide",
    "variants", "haplotype", "target_found",
    "crispr_bulge", "above_threshold", "is_control",
    "n_carriers", "has_orderable_carrier",
    "row_id", "fasta_id", "notes",
]


def read_tsv(path):
    """Header and rows of a results-style TSV.

    QUOTE_NONE: a TSV is not a CSV. A double quote in a cell is a double quote, and the
    default dialect joins lines until it closes, silently dropping every row between.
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
                raise LibraryError(
                    "%s is truncated: a row has %d of %d fields. Rows after the cut "
                    "would read as absent, which is a different fact from a damaged "
                    "file." % (os.path.basename(path), len(row), len(header)))
            yield dict(zip(header, [c.strip() for c in row]))


def read_fasta(path):
    """``{record name: sequence}``. The flanking run writes the SEQUENCES here and only
    their names in the TSV, so both files are required and they join on ``fasta_id``."""
    out, name, parts = {}, None, []
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(parts).upper()
                name, parts = line[1:].strip().split()[0], []
            elif name is not None:
                parts.append(line.strip())
    if name is not None:
        out[name] = "".join(parts).upper()
    return out


def _run_across(seq, lo, hi):
    """Longest homopolymer run in ``seq`` that uses a base from ``[lo, hi)`` AND one
    from outside it -- i.e. a run the barcode CREATED at a junction.

    A run lying wholly inside the flanking sequence is the genome's own and cannot be
    designed around; a run lying wholly inside the barcode is already refused by
    ``_barcode_ok``. Only the ones that straddle a boundary are this function's
    business, because only those a different barcode would remove.
    """
    worst = 0
    for b in (lo, hi):
        if not 0 < b < len(seq) or seq[b - 1] != seq[b]:
            continue
        ch, i, j = seq[b], b - 1, b
        while i and seq[i - 1] == ch:
            i -= 1
        while j + 1 < len(seq) and seq[j + 1] == ch:
            j += 1
        worst = max(worst, j - i + 1)
    return worst


def _junction_ok(cand, left, right, avoid, max_homopolymer):
    """Is ``cand`` still clean once its NEIGHBOURS are in place?

    WHY THIS EXISTS. A barcode is generated in isolation but ordered in context: it sits
    between the target and a constant handle, and the two junctions it makes are
    sequence the barcode is responsible for. Measured on a delivered pool, checking the
    barcode alone left 91 homopolymer runs over the limit across those junctions -- the
    worst a 6 nt T-run where a barcode ending ...GATT abutted a target starting TTTT --
    and one BsmBI site, the only restriction site in the whole pool, formed where a
    target ending ...GAGAC met a barcode starting G. An independently designed pool that
    did check the junctions had none of either. Both are designable around: a different
    barcode removes them. Reporting such a site as "the target's own genomic DNA" sends
    a solvable problem to a human as if it were unsolvable, which is what happened.

    ``left``/``right`` are the sequences that will flank the barcode AS ORDERED. The
    sense cassette is the reverse complement of that span, and both homopolymers and a
    restriction site WITH its reverse complement in ``avoid`` are strand-symmetric, so
    checking one strand checks both.
    """
    if left is None and right is None:
        return True
    left, right = (left or ""), (right or "")
    # A site is at most 8 nt here; 8 nt of context each side catches every one that can
    # straddle a junction. Homopolymers get the whole string, since a run has no bound.
    span = left + cand + right
    lo, hi = len(left), len(left) + len(cand)
    if max_homopolymer and _run_across(span, lo, hi) > max_homopolymer:
        return False
    for site in avoid.values():
        for pat in (site, _revcomp(site)):
            i = span.find(pat)
            while i >= 0:
                # only a hit that OVERLAPS the barcode is the barcode's to fix
                if i < hi and i + len(pat) > lo and not (i >= lo and i + len(pat) <= hi):
                    return False
                i = span.find(pat, i + 1)
    return True


def barcodes(n, length, avoid, seed_names, min_distance=DEFAULT_MIN_DISTANCE,
             gc_lo=DEFAULT_GC_LO, gc_hi=DEFAULT_GC_HI,
             max_homopolymer=DEFAULT_MAX_HOMOPOLYMER, contexts=None, reserved=None):
    """``n`` distinct target barcodes (tBCs) of ``length``, to the lab's constraints.

    DETERMINISTIC ON PURPOSE: the same library re-generated must give the same barcode
    to the same candidate, or a second synthesis order silently relabels everything and
    the first run's sequencing data can no longer be matched to it. The barcode is
    derived from the candidate's own identity, not from a counter or a random source.
    That is also what makes a tBC an IDENTIFIER OF THE TARGET rather than of the
    molecule -- it survives the target being edited, which is the point of it.

    THE CONSTRAINTS, and who asked for them (Slack, 2026-12-21, van Bauer / Lin):

      * ``min_distance`` -- minimum pairwise HAMMING distance, for error correction:
        a barcode read with up to ``(min_distance - 1) // 2`` substitutions still
        resolves to exactly one member. 3 corrects one error, 5 corrects two. This is
        the constraint that sets the length: 9 nt cannot carry a 10k pool at distance
        5, which is why the tBC went 9 -> 14.
      * ``gc_lo``/``gc_hi`` -- GC fraction bounds, for synthesis and amplification.
      * ``max_homopolymer`` -- longest run of one base (2 was asked for), because long
        runs mis-synthesise and mis-read.
      * ``avoid`` -- restriction sites, checked on BOTH STRANDS. Golden Gate assembly
        cuts at BsmBI (CGTCTC) and its reverse complement GAGACG is the same enzyme
        reading the other way: a barcode carrying either cuts the insert it labels.

    Distance is enforced greedily against everything already accepted, which gives a
    valid code (every pair is checked) though not a maximal one. Raising the length is
    the cure for exhaustion, and the error says so rather than quietly relaxing a
    constraint the wet lab asked for.

    ``contexts``, when given, is one ``(left, right)`` per seed name: the sequences the
    barcode will sit between AS ORDERED, so a draw that makes a homopolymer or a
    restriction site ACROSS a junction can be rejected. Context only ever rejects a
    draw; it never reorders the stream, so with ``contexts=None`` the output is
    byte-identical to what it was before this existed.

    ``reserved`` is a set of barcodes already committed to a pool that has been (or is
    about to be) SYNTHESISED. They are never reissued and every new barcode is kept
    ``min_distance`` away from them, so the two pools can be sequenced together. Pinning
    a returning member to the barcode it was ordered under is the caller's job -- see
    ``--reserve-barcodes`` -- because only the caller knows which member is which.
    """
    import hashlib

    alphabet = "ACGT"
    accepted = list(reserved or ())
    out = []
    for i, name in enumerate(seed_names):
        left, right = (contexts[i] if contexts else (None, None))
        bc = None
        for salt in range(1 << 22):
            h = hashlib.sha256(("%s|%d" % (name, salt)).encode("utf-8")).digest()
            # sha256 gives 32 bytes; rehash with the salt rolled in for longer barcodes
            raw = h
            while len(raw) < length:
                raw += hashlib.sha256(raw).digest()
            cand = "".join(alphabet[b & 3] for b in raw[:length])
            if not _barcode_ok(cand, avoid, gc_lo, gc_hi, max_homopolymer):
                continue
            if not _junction_ok(cand, left, right, avoid, max_homopolymer):
                continue
            if any(_hamming(cand, prev) < min_distance for prev in accepted):
                continue
            bc = cand
            break
        if bc is None:
            raise LibraryError(
                "could not find a %d nt barcode for %r meeting every constraint "
                "(Hamming >= %d from the %d already chosen%s, GC in [%.2f, %.2f], no "
                "homopolymer over %d %s, free of %s on either strand%s). A longer "
                "barcode is the cure: --barcode-length. Nothing here is relaxed "
                "silently, because each of these was asked for by the assay."
                % (length, name, min_distance, len(accepted),
                   " including %d reserved" % len(reserved) if reserved else "",
                   gc_lo, gc_hi, max_homopolymer,
                   "inside it or across either junction" if contexts else "inside it",
                   "/".join(sorted(avoid)) or "nothing",
                   " or across either junction" if contexts else ""))
        accepted.append(bc)
        out.append(bc)
    return out


def is_on_target(integrant, guide, offset, length):
    """Does this member's protospacer match the guide exactly (the ON-TARGET)?

    The on-target is a CONTROL and must be in the pool (van Bauer, Slack
    2026-12-21: "The on-target site is a control"). It is identified from the member
    itself rather than from a flag, so it cannot be lost by a filter upstream: the
    protospacer the integrant carries is compared to the guide, PAM excluded, and a
    perfect match IS the on-target by definition.

    Returns False rather than guessing when the offset/length are unusable.
    """
    try:
        off, ln = int(offset), int(length)
    except (TypeError, ValueError):
        return False
    if off < 0 or ln <= 0 or off + ln > len(integrant):
        return False
    proto = integrant[off:off + ln].upper()
    g = (guide or "").upper()
    # the guide carries its PAM as Ns (ACTGAAATCTGTAAGCAGGCNNN); compare the spacer
    spacer = g.rstrip("N")
    if not spacer or len(proto) < len(spacer):
        return False
    return proto[:len(spacer)] == spacer


def read_extra_targets(path):
    """Members supplied as SEQUENCE, with no alignment behind them.

    Some targets in a panel have no valid protospacer alignment at all -- a
    Caliper-GW nomination, for instance, is a 40-41 nt window (3 nt + 34 nt target +
    3 nt) with no PAM to orient on and no CRISPR-Bulge score, because the model has
    nothing to score. They are REAL panel members: van Bauer asked for them in the
    ABSOLVE-seq pool (2026-12-22, "we wish to include the 40 nt unaligned targets").

    They cannot come through extract-flanks, which exists to find and align targets.
    So they are read here as what they already are -- an id and a sequence -- and
    join the pool at the dedup step, which means they get a barcode from the SAME
    unique set as every other member and the same oligo construction. Nothing about
    them is inferred: no alignment, no score, no carriers, and `target_found` says
    `unaligned` rather than yes or no, because neither is true.

    Accepts TSV or CSV. Needs an id-like and a sequence-like column; a score column is
    carried through if present, and unknown columns are ignored. The sequence must be
    plain ACGT: an ambiguity code is a mixture, not a molecule, and an `allele` column
    is NOT honoured, because an unaligned target is neither a reference counterpart nor
    an alternative allele at a site.
    """
    if not path:
        return []
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    if not text.strip():
        return []
    head = text.splitlines()[0]
    delim = "\t" if head.count("\t") >= head.count(",") else ","
    rows = list(csv.DictReader(io.StringIO(text), delimiter=delim))
    cols = rows[0].keys() if rows else []
    id_c = _first_col(cols, ("locus_id", "id", "name", "target_id", "candidate_id"))
    seq_c = _first_col(cols, ("sequence", "integrant", "seq", "target_sequence"))
    if not (id_c and seq_c):
        raise LibraryError(
            "--extra-targets %s needs an id column (locus_id/id/name) and a sequence "
            "column (sequence/integrant/seq); found: %s"
            % (path, ", ".join(list(cols)[:8]) or "nothing"))
    score_c = _first_col(cols, ("crispr_bulge_score", "crispr_bulge", "score"))
    out = []
    for i, r in enumerate(rows):
        seq = str(r.get(seq_c, "")).strip().upper()
        if not seq:
            continue
        # THE SEQUENCE IS THE MOLECULE, so it is checked, not laundered. Stripping
        # anything non-ACGTN silently turned a U into nothing (an RNA target became a
        # DIFFERENT, shorter DNA molecule) and an IUPAC R or Y into nothing likewise,
        # while the flanks path refuses both. An N is worse: it is not one molecule but
        # a mixture of 4^n, ordered under one name and one barcode.
        bad = sorted(set(re.sub(r"[ACGT]", "", seq)))
        if bad:
            raise LibraryError(
                "--extra-targets %s: %s is not DNA -- it contains %s. An ambiguity code "
                "is a MIXTURE, not a molecule, and an oligo pool orders one sequence per "
                "name; resolve it to the base you mean (or split it into one row per "
                "base) before ordering."
                % (path, str(r.get(id_c, "")).strip() or "row %d" % (i + 1),
                   ", ".join(repr(c) for c in bad)))
        ident = str(r.get(id_c, "")).strip() or "extra_%d" % i
        out.append({
            # NOT "reference" even where the input says so. An unaligned target has no
            # alignment, so it is neither the reference counterpart of a site nor an
            # alternative allele at one -- and the header counts it as a third category.
            # Labelling it `reference` made the allele COLUMN read 111 reference where
            # the header beside it said 102, on a delivered file.
            "allele": "unspecified",
            "integrant": seq.upper(),
            "integrant_length": str(len(seq)),
            "pad_added": "-",
            "chrom": ident, "target_start": "-", "target_strand": "-",
            "guide": "-", "variants": "-", "haplotype": "-",
            # NOT "no": nothing looked for the target here, so neither yes nor no is
            # true, and "no" would read as "we checked and it is absent".
            "target_found": "unaligned",
            "crispr_bulge": (str(r.get(score_c, "")).strip() or "NA") if score_c
                            else "NA",
            "above_threshold": "unknown(unaligned)",
            "is_control": "-",
            "n_carriers": "0",
            "has_orderable_carrier": "unknown(unaligned)",
            "row_id": "-", "fasta_id": "-",
            "notes": "unaligned target supplied via --extra-targets (%s)"
                     % os.path.basename(path),
        })
    return out


def _ref_scores(path):
    """``{(chrom, start): float}`` of the REFERENCE alignment's CRISPR-Bulge score.

    Dan's rule is that a reference counterpart earns its place in the pool only when
    the REFERENCE itself is nominated -- "only included if the reference version is
    nominated at CRISPR-Bulge threshold score >0.0002". The number that decides it is
    the REF column, not the headline score, which is max(ALT, REF) and so passes a
    site on the strength of its variant alignment.

    Reads any TSV carrying a chromosome, a position and a CRISPR-Bulge REF column --
    the report's top1000.tsv, or the raw integrated_results.tsv.
    """
    if not path:
        return {}
    out = {}
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        rows = csv.DictReader((l for l in fh if not l.startswith("##")),
                              delimiter="\t")
        cols = rows.fieldnames or []
        chrom_c = _first_col(cols, ("Chromosome", "chrom", "#Chromosome"))
        pos_c = _first_col(cols, ("Position", "Start_coordinate_(highest_CRISPR_BULGE)",
                                  "Start_coordinate_(highest_CFD)", "target_start",
                                  "Site_start"))
        ref_c = _first_col(cols, ("CRISPR-Bulge_ref",
                                  "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)"))
        if not (chrom_c and pos_c and ref_c):
            raise LibraryError(
                "--ref-scores %s has no (chromosome, position, CRISPR-Bulge REF) "
                "columns I recognise. It wants the report's top1000.tsv or the run's "
                "integrated_results.tsv; found: %s"
                % (path, ", ".join(cols[:8]) or "nothing"))
        for r in rows:
            try:
                out[(str(r[chrom_c]).strip(), str(r[pos_c]).strip())] = float(r[ref_c])
            except (TypeError, ValueError, KeyError):
                continue
    return out


def _ref_lookup(ref_scores, chrom, target_start):
    """The REF score for a site, across the two coordinate conventions in play.

    ``extract-flanks`` writes ``target_start`` 1-BASED; the integrated table's
    ``Start_coordinate_(...)`` is 0-BASED. Joining them naively misses EVERY row --
    on a real run that silently turned the reference gate into "drop all reference
    members", which looks exactly like "they all scored low". So both are tried, and
    a site that matches under neither returns None and is counted as unjoined rather
    than as failing the gate.

    The CHROMOSOME is tried both ways for the same reason: a table carrying ``1`` where
    the flanks carry ``chr1`` joins nothing at all, and nothing about the resulting pool
    says so. (A table that genuinely nominates no site is a different thing, and the
    caller refuses rather than ships it -- see the join-rate check.)
    """
    try:
        pos = int(str(target_start).strip())
    except (TypeError, ValueError):
        return None
    chroms = [chrom]
    if chrom.startswith("chr"):
        chroms.append(chrom[3:])
    else:
        chroms.append("chr" + chrom)
    for c in chroms:
        for p in (pos, pos - 1, pos + 1):
            hit = ref_scores.get((c, str(p)))
            if hit is not None:
                return hit
    return None


def _first_col(cols, names):
    for n in names:
        if n in cols:
            return n
    return None


def _barcode_ok(bc, avoid, gc_lo, gc_hi, max_homopolymer):
    """Every per-barcode constraint, so one place decides what a legal tBC is."""
    if _homopolymer(bc) > max_homopolymer:
        return False
    gc = (bc.count("G") + bc.count("C")) / float(len(bc))
    if not (gc_lo <= gc <= gc_hi):
        return False
    return not _hits_site(bc, avoid)


def _hits_site(seq, avoid):
    """``seq`` carries one of ``avoid`` on EITHER strand.

    A recognition site on the reverse strand is the same enzyme: BsmBI reads CGTCTC,
    and a GAGACG in the sense strand IS a CGTCTC to the enzyme coming the other way.
    Checking one strand only would pass barcodes that cut.
    """
    up = seq.upper()
    for site in avoid.values():
        site = site.upper()
        if site in up or _revcomp(site) in up:
            return True
    return False


def _hamming(a, b):
    """Substitutions between two equal-length strings (they always are here)."""
    return sum(1 for x, y in zip(a, b) if x != y)


def _homopolymer(seq):
    """The longest run of one base."""
    best = run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best


def _norm_variants(text):
    s = str(text or "").strip()
    if not s or s.upper() in ("NA", "-", "."):
        return ""
    return ",".join(sorted(p.strip() for p in s.split(",") if p.strip()))


def _site_key(chrom, start, strand, variants):
    """What identifies a MOLECULE-OF-RECORD across two cuts of the same run.

    An integrant is a sequence, and a sequence changes the moment the window does: widen
    the downstream flank for a prime-editing RTT arm and every aligned integrant grows,
    so a ledger keyed on the sequence matches nothing and every member draws a fresh
    barcode -- orphaning whatever data the earlier order already produced.

    The site and its variant set do not change with the window. They are therefore what a
    barcode should follow. NOT candidate_id: a wider window can split one haplotype into
    two, which renumbers hap1..hapN, so the name moves even where the molecule does not.
    And a haplotype whose VARIANT SET differs genuinely is a different molecule and must
    draw its own barcode -- which falls out of keying on the set rather than the name.
    """
    return (str(chrom or "").strip(), str(start or "").strip(),
            str(strand or "").strip(), _norm_variants(variants))


def load_scores(path):
    """``{(chrom, variant set): row}`` from a per-haplotype companion, or ``{}``."""
    if not path:
        return {}
    best = {}
    for row in read_tsv(path):
        key = (row.get("chrom", ""), _norm_variants(row.get("variant_set", "")))
        if not key[1]:
            continue

        def val(r):
            try:
                return float(r.get("crispr_bulge", "NA"))
            except (TypeError, ValueError):
                return None

        prev = best.get(key)
        if prev is None or (val(row) is not None
                            and (val(prev) is None or val(row) > val(prev))):
            best[key] = row
    return best


def load_roster_carriers(path):
    """``{(chrom, variant set)}`` that have at least one ORDERABLE carrier."""
    if not path:
        return set()
    out = set()
    for row in read_tsv(path):
        if (row.get("orderable_accession") or "").startswith("yes"):
            out.add((row.get("chrom", ""), _norm_variants(row.get("variants", ""))))
    return out


def build(flanks, fasta, out_path, scores_path=None, roster_path=None,
          integrant_length=DEFAULT_INTEGRANT_LENGTH,
          barcode_length=DEFAULT_BARCODE_LENGTH,
          five_prime=DEFAULT_FIVE_PRIME, umi_length=DEFAULT_UMI_LENGTH,
          forward_tail=DEFAULT_FORWARD_TAIL,
          reverse_head=DEFAULT_REVERSE_HEAD, reverse_tail=DEFAULT_REVERSE_TAIL,
          avoid=None, min_score=None, bearing_only=True, length_policy="variable",
          pad_with="A", preset_name=None, log=None,
          min_distance=DEFAULT_MIN_DISTANCE, gc_lo=DEFAULT_GC_LO,
          gc_hi=DEFAULT_GC_HI, max_homopolymer=DEFAULT_MAX_HOMOPOLYMER,
          ref_scores_path=None, ref_min_score=DEFAULT_REF_MIN_SCORE,
          reserve_paths=None,
          extra_targets_path=None, vendor_csv=None):
    """Write the library. Returns ``(n_members, n_sites)``."""
    say = log or (lambda m: print(m, file=sys.stderr))
    if avoid is None:
        avoid = DEFAULT_AVOID
    else:
        # --avoid REPLACES the defaults. Reading it as "add one more enzyme" is the
        # natural reading of a flag called --avoid, and it would silently stop checking
        # the sites the vector is actually cloned with -- a pool assembled by BsmBI
        # Golden Gate, built with --avoid EcoRI=GAATTC, would never be checked for BsmBI.
        dropped = sorted(set(DEFAULT_AVOID) - set(avoid))
        if dropped:
            say("oligo-library: NOTE --avoid REPLACES the default site list, so %s "
                "%s no longer checked. Pass them again alongside yours if the vector "
                "still uses them." % (", ".join(dropped),
                                      "is" if len(dropped) == 1 else "are"))

    seqs = read_fasta(fasta)
    say("oligo-library: %d sequence(s) from %s"
        % (len(seqs), os.path.basename(fasta)))
    scores = load_scores(scores_path)
    orderable = load_roster_carriers(roster_path)
    if roster_path:
        say("oligo-library: %d haplotype(s) have an orderable carrier, per %s -- "
            "those can ALSO be tested by amplicon sequencing on a real line, which "
            "this assay does not require" % (len(orderable),
                                             os.path.basename(roster_path)))

    if length_policy not in ("variable", "drop", "pad"):
        raise LibraryError("--length-policy must be variable, drop or pad, not %r"
                           % length_policy)
    ref_scores = _ref_scores(ref_scores_path)
    # No table, no gate: a reference member that DOES spell the displayed protospacer
    # is then kept unconditionally, and the header says so, because a gate that
    # silently did not run is worse than none. One that does not spell it has nothing
    # to be judged by and is skipped -- see THE REFERENCE GATE below.
    ref_min = ref_min_score if ref_scores_path else None   # None == no table == no gate
    reserved_ledger, reserved_barcodes, reserved_sites = read_reserved(
        reserve_paths, barcode_length, reverse_head, reverse_tail)
    if reserve_paths:
        say("oligo-library: %d barcode(s) reserved from %d already-ordered pool(s); "
            "a returning molecule keeps the barcode it was ordered under and every "
            "new one is kept %d away from all of them"
            % (len(reserved_barcodes), len(reserve_paths), min_distance))
    members, sites, skipped = [], set(), collections.Counter()
    kept = collections.Counter()
    off_length = collections.Counter()
    padded = collections.Counter()
    n_rows = 0
    n_extra = 0
    ref_judged = ref_joined = 0
    first_ref_site = ""
    flank_window = flank_down = flank_up = ""
    for rec in read_tsv(flanks):
        n_rows += 1
        if n_rows == 1:
            flank_window = (rec.get("window_spec") or "").strip()
            flank_down = (rec.get("pad_downstream") or "").strip()
            flank_up = (rec.get("pad_upstream") or "").strip()
        found = (rec.get("target_found") or "").strip().lower()
        hap = rec.get("haplotype", "") or "-"
        allele = "reference" if hap.lower() in ("ref", "reference") else "alternative"
        if bearing_only and found != "yes" and allele != "reference":
            # An ALT haplotype that does not spell the protospacer+PAM cannot be
            # edited, so a stand-in for it measures nothing. 54% of carrier entries on
            # a delivered run sit on such rows.
            #
            # A REFERENCE row is NOT judged here, and used to be. `target_found` asks
            # whether THIS sequence spells the row's DISPLAYED protospacer; at a site
            # where the VARIANT creates or improves the match the reference
            # legitimately spells something else -- which is the very fact the
            # reference counterpart exists to measure. Judging it here discarded 75 of
            # 181 sites' internal controls on a delivered run, the SBDS paralog at
            # chr7:66994207 (1 mismatch from the guide, 27 carriers) among them, and
            # made --ref-scores a no-op: the gate below never saw the rows it is for.
            # A reference row is judged by THE REFERENCE GATE, on its own REF score.
            # A row with NO SEQUENCE is counted as that, not as "does not bear the
            # target": a haplotype deleting its whole window has nothing to bear it
            # with. Counting them together put 10 of them under the bearing label on a
            # real run and made the ALT arithmetic in the docs come out 10 short of the
            # flanks file, which cost a reviewer an afternoon.
            if not seqs.get(rec.get("fasta_id", "")):
                skipped["no-sequence-in-the-fasta"] += 1
                continue
            skipped["alt-does-not-bear-the-target"] += 1
            continue
        fid = rec.get("fasta_id", "")
        seq = seqs.get(fid)
        if not seq:
            skipped["no-sequence-in-the-fasta"] += 1
            continue
        if not _DNA.match(seq):
            skipped["sequence-is-not-dna"] += 1
            continue
        if "N" in seq:
            # An N cannot be synthesised as one defined molecule.
            skipped["sequence-contains-N"] += 1
            continue
        if integrant_length and len(seq) != integrant_length and length_policy == "pad":
            # PADDED TO A FIXED LENGTH, AND SAID SO. The filler is NOT genomic -- we
            # only have the bases extract-flanks cut -- so it is a stated constant,
            # written into pad_added on the row. For genomic context instead, re-cut
            # the flanks at a wider window; the tool reads whatever that gives.
            short = integrant_length - len(seq)
            if short > 0:
                left = short // 2
                seq = (pad_with * integrant_length)[:left] + seq + \
                      (pad_with * integrant_length)[:short - left]
                pad_note = "+%dnt non-genomic filler" % short
            else:
                skipped["longer-than-%d-cannot-pad" % integrant_length] += 1
                continue
        else:
            pad_note = ""
        if integrant_length and len(seq) != integrant_length:
            # KEPT UNLESS ASKED OTHERWISE. An indel or a bulge MOVES the target span,
            # so a haplotype's integrant is legitimately not the nominal length: on
            # the delivered run 127 of 236 members are 27..41 nt rather than 32.
            # Dropping them by default discarded most of the library silently -- and
            # they are exactly the candidates an indel-aware tool exists to surface.
            # The distribution is reported once the pool is final; --length-policy
            # drop makes it a filter, which is a vector decision, not ours.
            if length_policy == "drop":
                skipped["length-%d-not-%d" % (len(seq), integrant_length)] += 1
                continue

        chrom = rec.get("chrom", "")
        variants = rec.get("variants", "")
        key = (chrom, _norm_variants(variants))
        _on_target = is_on_target(seq, rec.get("guide", ""),
                                  rec.get("target_offset"), rec.get("target_len"))
        srow = scores.get(key) or {}
        if min_score is not None:
            # A MEMBER WITH NO SCORE IS NOT A MEMBER THAT PASSED. load_scores keys on
            # the variant set, so a REFERENCE counterpart never has a score row at all
            # (102 of 236 on the delivered pool) and float("nan") < threshold is False
            # -- they sailed through under a header reading "FILTERED at >= 0.4" with
            # nothing compared and nothing said. Keeping them is right, since the
            # reference gate is what judges them; counting them silently is not.
            raw = srow.get("crispr_bulge", "")
            try:
                val = float(raw)
            except (TypeError, ValueError):
                val = None
            if val is None or val != val:        # missing, unparseable, or NaN
                if allele == "reference" or _on_target:
                    kept["reference-has-no-crispr_bulge-row-so---min-score-did-not-"
                         "judge-it (the reference gate does)"] += 1
                else:
                    skipped["no-crispr_bulge-score-to-compare-to---min-score"] += 1
                    continue
            elif val < min_score:
                skipped["below-min-score"] += 1
                continue

        # THE REFERENCE GATE. A reference counterpart is in the pool only where the
        # REFERENCE alignment is itself nominated -- the headline score would pass it
        # on the strength of the variant alignment, since that score is max(ALT, REF).
        # The ON-TARGET is exempt: it is a control, and a control that drops out when
        # it scores low is not a control.
        ref_note = ""
        if allele == "reference" and not _on_target:
            # `is not None`, NOT truthiness: --ref-min-score 0 means "keep every
            # reference counterpart the table nominates at all", and reading it as
            # falsy sent control to the else-branch below, which skips the row for
            # want of a table that WAS supplied -- reproducing the exact defect this
            # gate exists to fix, in silence.
            if ref_min is not None:
                ref_judged += 1
                if not first_ref_site:
                    first_ref_site = "%s:%s" % (chrom, rec.get("target_start", ""))
                rs = _ref_lookup(ref_scores, chrom, rec.get("target_start", ""))
                if rs is None:
                    skipped["reference-no-ref-score"] += 1
                    continue
                ref_joined += 1
                if rs <= ref_min:
                    skipped["reference-below-%g" % ref_min] += 1
                    continue
                if found != "yes":
                    kept["reference-counterpart-the-variant-improves-on"] += 1
                    ref_note = ("reference counterpart: does NOT spell the row's "
                                "displayed protospacer, because the variant creates "
                                "or improves the match; kept on its own REFERENCE "
                                "CRISPR-Bulge score %g" % rs)
            elif found != "yes" and bearing_only:
                # WITHOUT a score table there is nothing to judge a non-bearing
                # reference row BY, and admitting it unconditionally would put the
                # whole reference half of the run into the pool -- the opposite of the
                # rule ("only included if the reference version is nominated at
                # CRISPR-Bulge threshold score > 0.0002"). The table is the run's own
                # integrated_results.tsv, so this asks for nothing new to be
                # downloaded; it asks for the file the search already wrote.
                #
                # `and bearing_only`: --include-non-bearing asks for exactly these rows,
                # and judging is what the flag turns off. Without it this branch dropped
                # them anyway, which is a regression against 2.10.2's single gate.
                skipped["reference-not-bearing-and-no-ref-scores-to-judge-it"] += 1
                continue
        sites.add((chrom, rec.get("target_start", ""), rec.get("target_strand", ""),
                   rec.get("guide", "")))
        members.append({
            "allele": allele,
            "integrant": seq,
            "integrant_length": str(len(seq)),
            "pad_added": pad_note or "-",
            "chrom": chrom,
            "target_start": rec.get("target_start", "") or "-",
            "target_strand": rec.get("target_strand", "") or "-",
            "guide": rec.get("guide", "") or "-",
            "variants": variants or "-",
            "haplotype": hap,
            "target_found": found or "unknown",
            "crispr_bulge": srow.get("crispr_bulge", "NA") if srow else (
                "not-joined" if scores_path else "no-scores-file"),
            "above_threshold": srow.get("above_threshold", "unknown") if srow else (
                "unknown(not-joined)" if scores_path else "unknown(no-scores-file)"),
            "is_control": "on-target" if _on_target else "-",
            "n_carriers": rec.get("n_carriers", "") or "0",
            "has_orderable_carrier": "yes" if key in orderable else (
                "no" if roster_path else "unknown(no-roster)"),
            "row_id": rec.get("row_id", "") or "-",
            "fasta_id": fid,
            "notes": "; ".join(x for x in (rec.get("notes", "") or "",
                                            ref_note) if x) or "-",
        })

    for reason, n in sorted(kept.items()):
        say("oligo-library: KEPT %d candidate(s): %s" % (n, reason))
    for reason, n in sorted(skipped.items()):
        say("oligo-library: skipped %d candidate(s): %s" % (n, reason))

    # A REF-SCORE TABLE THAT JOINS NOTHING IS A BROKEN JOIN, NOT A VERDICT. Coordinate
    # convention is tried both ways and so is the chr prefix; if after that not one
    # reference site matched, the table is not about this run -- wrong file, wrong
    # chromosome naming, wrong column. The resulting pool has NO internal control at any
    # site, and it looks exactly like a pool whose references all scored low: the build
    # exits 0, the header says "0 reference", and oligo_library_check's D9 passes
    # because having no reference members satisfies it. So refuse instead, and name what
    # was actually compared.
    if ref_judged and not ref_joined:
        raise LibraryError(
            "--ref-scores matched NONE of the %d reference site(s) in %s. Both "
            "coordinate conventions and both chromosome namings were tried, so this is "
            "a join failure, not a score verdict -- every reference counterpart would "
            "be dropped and the pool would ship with no internal control. Check that "
            "the table is this run's own integrated_results.tsv (first flank site: "
            "%s). Omitting --ref-scores builds without the gate, which keeps only the "
            "reference rows that DO bear the protospacer."
            % (ref_judged, os.path.basename(ref_scores_path or "the table"),
               first_ref_site or "none"))
    if ref_judged and ref_joined * 2 < ref_judged:
        say("oligo-library: WARNING --ref-scores matched only %d of %d reference "
            "site(s) (%.0f%%). The unmatched ones are skipped as unjudgeable, not as "
            "low-scoring; a partial join usually means the table is from a different "
            "run or a different window."
            % (ref_joined, ref_judged, 100.0 * ref_joined / ref_judged))

    if not members:
        raise LibraryError(
            "no candidate survived: %s. An empty library reads as 'there is nothing "
            "worth testing', which is a claim this file cannot make -- it only knows "
            "that nothing in %s met the filters."
            % (", ".join("%s=%d" % kv for kv in sorted(skipped.items())) or "none read",
               os.path.basename(flanks)))

    # UNALIGNED TARGETS join here -- before dedup, so they draw barcodes from the
    # SAME unique set as everything else and an unaligned sequence that duplicates an
    # aligned one collapses into one molecule rather than two identical oligos.
    extras = read_extra_targets(extra_targets_path)
    if extras:
        say("oligo-library: %d unaligned target(s) from %s (no alignment, no score -- "
            "they are carried as given)" % (len(extras), extra_targets_path))
        n_extra = len(extras)
        members.extend(extras)

    # DEDUPLICATED BY SEQUENCE. Two candidates with the identical integrant are one
    # molecule in the pool: synthesising both wastes a slot and makes the two
    # indistinguishable in the sequencing data, since the read IS the sequence.
    by_seq = collections.OrderedDict()
    for m in members:
        by_seq.setdefault(m["integrant"], []).append(m)
    dupes = sum(len(v) - 1 for v in by_seq.values())
    if dupes:
        say("oligo-library: %d candidate(s) share an integrant with another and are "
            "written once, with every site they stand for named in notes -- the read "
            "IS the sequence, so two identical molecules cannot be told apart" % dupes)

    # WHICH member of the group keeps the row matters, because the row is the only thing
    # that says what the molecule IS. Taking whichever was read first put the guide's own
    # REFERENCE on-target into a delivered pool labelled `alternative` at a paralogous
    # locus, requiring a variant 27 people carry -- true of one identity of that molecule,
    # false of the one that holds in everybody. Prefer the identity with the fewest
    # preconditions: a control first, then a reference allele, then input order.
    def _survivor(group):
        def rank(g):
            return (0 if g.get("is_control") not in (None, "", "-") else 1,
                    0 if g.get("allele") == "reference" else 1)
        return min(range(len(group)), key=lambda i: rank(group[i]) + (i,))

    rows = []
    names = []
    for seq, group in by_seq.items():
        k = _survivor(group)
        first = dict(group[k])
        if len(group) > 1:
            extra = "; also " + ", ".join(
                "%s:%s(%s)" % (g["chrom"], g["target_start"],
                               "ref" if g["allele"] == "reference" else
                               (g["variants"] if g["variants"] != "-" else "alt"))
                for i, g in enumerate(group) if i != k)
            first["notes"] = (first["notes"] if first["notes"] != "-" else "") + extra
        names.append("%s:%s:%s:%s" % (first["chrom"], first["target_start"],
                                      first["allele"], first["variants"]))
        rows.append(first)

    # THE LENGTH DISTRIBUTION IS THE POOL'S, not the candidate stream's. Counted at the
    # length test it ran BEFORE the reference gate and before dedup, so it named lengths
    # no member in the file has (two of them on the delivered run, and 161 where the file
    # holds 118) and contradicted the mixed-length WARNING printed from the rows
    # themselves. Recounted here, after every drop, every extra and every collapse.
    off_length = collections.Counter(
        len(r["integrant"]) for r in rows
        if integrant_length and len(r["integrant"]) != integrant_length
        and r.get("pad_added", "-") == "-")
    padded = collections.Counter(
        len(r["integrant"]) for r in rows if r.get("pad_added", "-") != "-")
    # THE FLANKS FILE RECORDS THE WINDOW IT WAS CUT AT. Nothing used to read it, so
    # feeding nuclease flanks (3/6) to the prime-editing preset (expecting 3/13) built a
    # pool of 32-mers, shipped it under a header promising a 13 nt RTT arm, and explained
    # every single off-nominal member with "an indel or a bulge MOVES the target span, so
    # this is the genome, not an error". That sentence is true of a scattering and false
    # of a wholesale mismatch -- and the wholesale case is the QUIETEST, because when
    # every member is wrong by the same amount the mixed-length WARNING never fires.
    #
    # Refuse rather than warn: the output is oligos a lab orders, the geometry is the one
    # thing the preset exists to fix, and there is no reading under which 236 of 236
    # members being 7 nt short is what the user meant.
    if integrant_length and flank_down.isdigit() and flank_up.isdigit():
        expect_down = integrant_length - int(flank_up) - DEFAULT_SPACER_PAM
        if int(flank_down) != expect_down:
            raise LibraryError(
                "the flanks were cut at %s and this build wants a %d nt integrant, which "
                "needs %d nt beyond the PAM, not %s. Every member would be %d nt off, "
                "which is a mismatched WINDOW and not the genome -- re-cut the flanks "
                "with `extract-flanks --preset %s` (or pass --integrant-length %d to "
                "build at the window you actually have)."
                % (flank_window or "an unrecorded window", integrant_length, expect_down,
                   flank_down, abs(int(flank_down) - expect_down),
                   "prime-editing" if expect_down == 13 else "oligo",
                   int(flank_up) + DEFAULT_SPACER_PAM + int(flank_down)))

    if off_length or padded:
        total = sum(off_length.values()) + sum(padded.values())
        what = {"variable": "KEPT at their own lengths, so the pool is MIXED-LENGTH",
                "drop": "DROPPED (--length-policy drop)",
                "pad": "PADDED to %d nt with non-genomic filler, recorded per row in "
                       "pad_added" % integrant_length}[length_policy]
        say("oligo-library: %d member(s) are not the nominal %d nt (%s). An indel "
            "or a bulge MOVES the target span, so this is the genome, not an error -- "
            "and these are the candidates an indel-aware tool exists to surface. They "
            "are %s."
            % (total, integrant_length,
               ", ".join("%dnt=%d" % kv for kv in
                         sorted(list(off_length.items()) + list(padded.items()))),
               what))

    # THE NAME MUST BE UNIQUE, because it is what the vendor prints on the tube and
    # what every downstream join keys on. A site with more than one observed haplotype
    # produces several members at one coordinate with one allele, and naming them all
    # <chrom>_<start>_alt gave a DELIVERED pool 219 members under 207 names: twelve
    # rows sharing a name with a different molecule. Where a base name is claimed more
    # than once, every member holding it gains its haplotype -- all of them, not just
    # the later ones, so the name does not depend on the order the file was read in.
    def _base_id(row):
        if row["target_found"] == "unaligned":
            # its id IS its identity; there is no coordinate or allele to build from
            return row["chrom"]
        return "%s_%s_%s" % (row["chrom"], row["target_start"],
                             "alt" if row["allele"] == "alternative" else "ref")

    # The haplotype label alone is not always enough: two guides of a multi-guide panel
    # can nominate one coordinate, the same start can be hit on both strands, and two
    # --extra-targets can share an id (where the label is "-" and adds nothing). A
    # collision used to abort the whole build in _check, after the work was done, with
    # no way round it but editing the input -- so widen the name until it is unique
    # instead, using what is already on the row.
    def _unique_ids(rows):
        base = [_base_id(r) for r in rows]
        for extra in (lambda r: r.get("haplotype") or "",
                      lambda r: (r.get("target_strand") or "").replace("+", "fwd")
                                                             .replace("-", "rev"),
                      lambda r: r.get("row_id") or ""):
            seen = collections.Counter(base)
            if max(seen.values(), default=0) == 1:
                break
            base = [b if seen[b] == 1 else "%s_%s" % (b, extra(r) or "x")
                    for b, r in zip(base, rows)]
        # last resort: an ordinal, so the build never dies on a name
        seen = collections.Counter(base)
        if max(seen.values(), default=0) > 1:
            used, out = collections.Counter(), []
            for b in base:
                out.append(b if seen[b] == 1 else "%s_%d" % (b, used[b] + 1))
                used[b] += 1
            base = out
        return base

    _ids = _unique_ids(rows)

    # The barcode is generated IN CONTEXT: what it will sit between once ordered, so a
    # draw that makes a homopolymer or a restriction site across either junction is
    # rejected rather than shipped. Context can only reject a draw, never reorder the
    # stream, so a run without it is unchanged.
    # A member already in a pool that has been ordered keeps the barcode it was ordered
    # under. Regenerating it would relabel a molecule already in a freezer and make the
    # two runs' reads impossible to pool -- the exact failure --reserve-barcodes exists
    # to prevent. Pinned members are settled first and never consume a fresh draw.
    # TWO KEYS, SEQUENCE FIRST. The integrant is the stronger claim -- it is the same
    # molecule, byte for byte -- so it wins where it matches. The site key catches the
    # case the sequence key cannot: the SAME site and the SAME variant set, cut at a
    # different window. Changing the downstream flank from 6 to 13 for a prime-editing
    # RTT arm moves every aligned integrant, so without this every member would draw a
    # new barcode and the earlier order's reads would map to nothing.
    ledger = reserved_ledger or {}
    site_ledger = reserved_sites or {}
    pinned, pinned_by = [], []
    for r in rows:
        bc = ledger.get(r["integrant"])
        how = "sequence" if bc else None
        if not bc and site_ledger and r.get("target_found") != "unaligned":
            bc = site_ledger.get(_site_key(r.get("chrom"), r.get("target_start"),
                                           r.get("target_strand"), r.get("variants")))
            how = "site" if bc else None
        pinned.append(bc)
        pinned_by.append(how)
    adopted = sum(1 for p in pinned if p)
    by_site = sum(1 for h in pinned_by if h == "site")
    if by_site:
        say("oligo-library: %d of those %d matched on their SITE and variant set rather "
            "than on the sequence -- the same molecule cut at a different window. Their "
            "integrant is NOT the one that was ordered; only the barcode carries over."
            % (by_site, adopted))
    # A RESERVED POOL THAT ADOPTS NOTHING IS WORTH SAYING OUT LOUD. From a vendor order
    # the barcode is recovered BY POSITION, so a file whose tBC is not --barcode-length
    # (the paper's 9 against this lab's 14, say) slices into the target: the derived
    # integrant is short, matches no member, every returning molecule quietly draws a
    # SECOND barcode, and the only visible sign is a number nobody computes. Keeping
    # barcodes clear of an unrelated pool is also legitimate, so this warns rather than
    # refuses -- but it never happens silently.
    if ledger and not adopted:
        say("oligo-library: WARNING none of the %d reserved molecule(s) is in this "
            "build, so every member here draws a NEW barcode. That is right if the "
            "reserved pool is a different panel you are only keeping clear of. If it "
            "is meant to be the same panel, the likely cause is a vendor file whose "
            "target barcode is not %d nt -- it is sliced by position, so a different "
            "length shifts into the target and matches nothing."
            % (len(ledger), barcode_length))
    # A PINNED barcode never passes through barcodes(), so it meets none of the
    # constraints this run was asked for -- it only ever met whatever the earlier order
    # was built to. Keeping it is still right (the molecule is already in a freezer), but
    # shipping it in silence under a header that states the constraints unconditionally is
    # not: a reserved pool built to a looser spec would put a GC-0.86 or BsmBI-carrying
    # barcode into this file with nothing said. Re-run both predicates on each one and say
    # what fails.
    for row, bc in zip(rows, pinned):
        if not bc:
            continue
        why = []
        if not _barcode_ok(bc, avoid, gc_lo, gc_hi, max_homopolymer):
            why.append("the constraints this run asks for (GC, homopolymer or a "
                       "forbidden site)")
        if not _junction_ok(bc, _revcomp(row["integrant"]), reverse_tail, avoid,
                            max_homopolymer):
            why.append("the junctions it makes with THIS integrant")
        if why:
            say("oligo-library: NOTE %s keeps barcode %s from an already-ordered pool, "
                "and it does not meet %s. It is kept because the molecule is already "
                "ordered under it -- re-barcoding would orphan that order's data -- but "
                "this pool does not meet the header's constraints on that row."
                % (row.get("row_id") or row.get("chrom", "?"), bc,
                   " nor ".join(why)))
    fresh_ix = [i for i, p in enumerate(pinned) if not p]
    fresh = barcodes(len(fresh_ix), barcode_length, avoid,
                     [names[i] for i in fresh_ix],
                     min_distance=min_distance, gc_lo=gc_lo, gc_hi=gc_hi,
                     max_homopolymer=max_homopolymer,
                     contexts=[(_revcomp(rows[i]["integrant"]), reverse_tail)
                               for i in fresh_ix],
                     reserved=sorted(reserved_barcodes or ()))
    for i, bc in zip(fresh_ix, fresh):
        pinned[i] = bc

    for row, bc, cid, how in zip(rows, pinned, _ids, pinned_by):
        row["candidate_id"] = cid
        row["barcode"] = bc
        if how:
            # ON THE ROW, not only in the header's count. Which members are already in a
            # freezer is the one thing a lab needs per-molecule when deciding what to
            # synthesise, and a total at the top of the file cannot answer it.
            row["notes"] = ((row["notes"] + "; ") if row["notes"] != "-" else "") + \
                ("ALREADY-ORDERED: kept the barcode this molecule was ordered under"
                 if how == "sequence" else
                 "ALREADY-ORDERED(by site): same site and variant set, cut at a "
                 "different window -- the barcode carries over, the integrant does not")
        row["forward_oligo"] = "%s%s%s" % (five_prime, "N" * umi_length, forward_tail)
        row["reverse_oligo"] = "%s%s%s%s" % (reverse_head, _revcomp(row["integrant"]),
                                             bc, reverse_tail)

    if adopted:
        say("oligo-library: %d member(s) already in a reserved pool kept the barcode "
            "they were ordered under; %d new barcode(s) were generated clear of every "
            "reserved one" % (adopted, len(rows) - adopted))

    _check(rows, avoid, say, min_distance=min_distance,
           reverse_head=reverse_head, reverse_tail=reverse_tail)

    with io.open(out_path, "w", encoding="utf-8", newline="") as out:
        out.write(header_text(flanks, fasta, scores_path, roster_path, rows,
                              integrant_length, barcode_length, avoid, min_score,
                              preset_name, five_prime, umi_length, forward_tail,
                              reverse_head, reverse_tail, length_policy,
                              min_distance=min_distance, gc_lo=gc_lo, gc_hi=gc_hi,
                              max_homopolymer=max_homopolymer,
                              adopted=adopted, n_reserved=len(reserved_barcodes),
                              ref_scores_path=ref_scores_path, ref_min=ref_min))
        writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore",
                                quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    # THE TRANSCRIPT MUST RECONCILE. The first line counts the FASTA's sequences, but the
    # loop reads the TSV's ROWS, and the two differ whenever a haplotype deletes its whole
    # window (10 of 1,257 on a real run). A reader auditing an order then cannot make the
    # numbers add up -- measured: a reviewer concluded a skip count must be wrong when it
    # was right. State the row count and the balance, so the arithmetic closes on the page.
    _skipped = sum(skipped.values())
    say("oligo-library: %d flank row(s) read - %d skipped + %d unaligned - %d collapsed "
        "= %d member(s)" % (n_rows, _skipped, n_extra, dupes,
                            n_rows - _skipped + n_extra - dupes))
    # THE ORDER ITSELF, on request. The .tsv is the record; what a vendor takes is two
    # columns. Without this the last step of the job -- "turn this into a file I can send"
    # -- was left to the reader, who has to know that reverse_oligo is the one to order
    # and that forward_oligo is one primer, not 236 of them.
    if vendor_csv:
        with io.open(vendor_csv, "w", encoding="utf-8", newline="") as vf:
            w = csv.writer(vf, lineterminator="\n")
            w.writerow(["Name", "Sequence", "Length_nt"])
            for r in rows:
                w.writerow([r["candidate_id"], r["reverse_oligo"],
                            len(r["reverse_oligo"])])
        fwd = sorted({r["forward_oligo"] for r in rows})
        say("oligo-library: %d oligo(s) to order -> %s. The forward oligo is NOT in it: "
            "it is %s (%d nt, %d degenerate UMI position(s)), ordered ONCE for the whole "
            "pool, not once per member."
            % (len(rows), vendor_csv,
               fwd[0] if len(fwd) == 1 else "%d distinct sequences" % len(fwd),
               len(fwd[0]) if len(fwd) == 1 else 0,
               fwd[0].count("N") if len(fwd) == 1 else 0))
    say("oligo-library: %d member(s) over %d site(s) -> %s"
        % (len(rows), len(sites), out_path))
    return len(rows), len(sites)


def _revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_reserved(paths, barcode_length, reverse_head, reverse_tail):
    """``({integrant: barcode}, {barcode})`` from pools that are already ordered.

    WHY. Barcodes are a function of the candidate's identity, so two pools designed
    independently give the same molecule two different barcodes -- measured on a real
    pair, 174 integrants were in both pools and NONE of them shared a barcode, and the
    closest pair across the pools was Hamming 3 where the spec is 5. The two could
    therefore be neither mixed nor demultiplexed against one map. This reads the pool
    that has already been committed so a follow-up order can extend it instead of
    competing with it: a returning molecule keeps its barcode, and a new one is kept
    ``min_distance`` away from every barcode already spoken for.

    Accepts this tool's own TSV, or a vendor order (CSV with Name/Sequence columns, or
    FASTA) of oligos in the assay's geometry. From a vendor order the barcode is
    recovered BY POSITION, which is only safe if the geometry is exactly right -- so
    every record must begin with ``reverse_head`` and end with ``reverse_tail``, and a
    record that does not is refused by name rather than silently mis-sliced.
    """
    ledger, seen = collections.OrderedDict(), {}
    sites = collections.OrderedDict()
    for path in (paths or ()):
        with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
            head = fh.read(8192)
        pairs = []
        if "\t" in head and "candidate_id" in head:
            for r in read_tsv(path):
                bc, integ = (r.get("barcode") or "").strip(), (r.get("integrant") or "").strip()
                if bc and integ:
                    pairs.append((r.get("candidate_id", "?"), integ.upper(), bc.upper()))
                # THE SITE LEDGER IS OURS ALONE. It needs coordinates and a variant set,
                # which only this tool's TSV carries -- a vendor Name,Sequence order has
                # neither, so there is nothing to key on and nothing is guessed from it.
                if bc and r.get("chrom") and (r.get("target_found") or "") != "unaligned":
                    k = _site_key(r.get("chrom"), r.get("target_start"),
                                  r.get("target_strand"), r.get("variants"))
                    prev = sites.get(k)
                    if prev is not None and prev != bc.upper():
                        raise LibraryError(
                            "--reserve-barcodes: %s carries barcode %s in one reserved "
                            "pool and %s in another. One molecule cannot have two "
                            "barcodes; resolve it before extending the order."
                            % (r.get("candidate_id", "?"), prev, bc.upper()))
                    sites[k] = bc.upper()
        else:
            if path.lower().endswith((".fa", ".fasta")):
                raw = list(read_fasta(path).items())
            else:
                with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
                    rdr = csv.DictReader(fh)
                    cols = rdr.fieldnames or []
                    nc = _first_col(cols, ("Name", "name", "id", "target_id"))
                    sc = _first_col(cols, ("Sequence", "sequence", "seq", "oligo"))
                    if not (nc and sc):
                        raise LibraryError(
                            "--reserve-barcodes %s: expected a Name and a Sequence "
                            "column (or this tool's own TSV); found %s"
                            % (path, ", ".join(cols[:6]) or "nothing"))
                    raw = [(r[nc], (r[sc] or "").strip().upper()) for r in rdr]
            for name, oligo in raw:
                if not (oligo.startswith(reverse_head) and oligo.endswith(reverse_tail)):
                    raise LibraryError(
                        "--reserve-barcodes %s: %r is not in this assay's geometry "
                        "(it must start %s and end %s). The barcode is read by "
                        "position, so a record of another shape would be mis-sliced; "
                        "refusing rather than guessing."
                        % (path, name, reverse_head, reverse_tail))
                mid = oligo[len(reverse_head):len(oligo) - len(reverse_tail)]
                if len(mid) <= barcode_length:
                    raise LibraryError(
                        "--reserve-barcodes %s: %r has only %d nt between the handles, "
                        "too short to hold a target and a %d nt barcode"
                        % (path, name, len(mid), barcode_length))
                pairs.append((name, _revcomp(mid[:-barcode_length]),
                              mid[-barcode_length:]))
        for name, integ, bc in pairs:
            if len(bc) != barcode_length:
                raise LibraryError(
                    "--reserve-barcodes %s: %r carries a %d nt barcode but this run "
                    "uses %d nt. Mixing barcode lengths in one pool is not a thing "
                    "the demultiplexer can undo."
                    % (path, name, len(bc), barcode_length))
            prev = ledger.get(integ)
            if prev is not None and prev != bc:
                raise LibraryError(
                    "--reserve-barcodes: the integrant of %r carries barcode %s in one "
                    "reserved pool and %s in another. One molecule cannot have two "
                    "barcodes; resolve it before extending the order." % (name, prev, bc))
            ledger[integ] = bc
            seen[bc] = name
    return ledger, set(seen), sites


def _check(rows, avoid, say, min_distance=None, reverse_head="", reverse_tail=""):
    """Everything that would cost a synthesis order, checked before it is placed."""
    seen = {}
    for r in rows:
        if r["barcode"] in seen:
            raise LibraryError(
                "barcode %s is on both %s and %s. Two members sharing a barcode cannot "
                "be told apart in the sequencing data."
                % (r["barcode"], seen[r["barcode"]], r["candidate_id"]))
        seen[r["barcode"]] = r["candidate_id"]
    # The NAME has to be unique too: it is what the vendor prints and what every
    # downstream join keys on. Barcode uniqueness alone let a delivered pool ship 219
    # members under 207 names.
    named = {}
    for r in rows:
        if r["candidate_id"] in named:
            raise LibraryError(
                "candidate_id %s is on two different molecules (%s and %s). The name "
                "is what the order is placed under, so it cannot be ambiguous."
                % (r["candidate_id"], named[r["candidate_id"]], r["integrant"]))
        named[r["candidate_id"]] = r["integrant"]
    # Audit the distance ACTUALLY achieved, including any barcode adopted from an
    # already-ordered pool, rather than trusting the one that was asked for.
    if min_distance:
        bcs = [r["barcode"] for r in rows]
        worst, pair = None, None
        for i in range(len(bcs)):
            for j in range(i + 1, len(bcs)):
                d = _hamming(bcs[i], bcs[j])
                if worst is None or d < worst:
                    worst, pair = d, (rows[i]["candidate_id"], rows[j]["candidate_id"])
        if worst is not None and worst < min_distance:
            raise LibraryError(
                "the closest two barcodes in this pool are Hamming %d apart (%s and "
                "%s) but %d was asked for, so a read with %d substitution(s) could be "
                "resolved to the wrong member. This can only happen when barcodes came "
                "from more than one source; reconcile them before ordering."
                % (worst, pair[0], pair[1], min_distance, (worst + 1) // 2))
        if worst is not None:
            say("oligo-library: closest two barcodes are Hamming %d apart (>= %d was "
                "asked for), so a read with up to %d substitution(s) still resolves to "
                "one member" % (worst, min_distance, (worst - 1) // 2))
    lengths = set(len(r["integrant"]) for r in rows)
    if len(lengths) > 1:
        say("oligo-library: WARNING the integrants are not all one length (%s). A "
            "pool of mixed lengths is synthesisable but the vector geometry and the "
            "read layout assume one; check this is deliberate."
            % ", ".join(str(x) for x in sorted(lengths)))
    for r in rows:
        rct = _revcomp(r["integrant"])
        lo = len(r["reverse_oligo"]) - len(reverse_tail) - len(r["barcode"])
        hi = lo + len(r["barcode"])
        for enzyme, site in avoid.items():
            if site not in r["reverse_oligo"]:
                continue
            # WHERE it sits decides whether anything can be done about it. One wholly
            # inside the integrant is the target's own genomic DNA and no design moves
            # it. One that STRADDLES a junction was made by the barcode meeting the
            # target, and a different barcode removes it -- calling that "genomic" sent
            # a solvable problem to a human as if it were not, on a delivered pool.
            # ONLY a hit that touches the BARCODE is the barcode's to fix, and only
            # those are an error. A hit wholly inside the integrant is the target's own
            # genomic DNA; one that straddles the constant 5' HANDLE and the integrant
            # is equally beyond reach -- the barcode sits 30+ nt away and no draw moves
            # it, so raising "the generator is meant to reject such a draw" there was
            # wrong, and it killed the whole build. DEFAULT_REVERSE_HEAD ends ...GATCT,
            # so an integrant ending TTAATTA completes PacI across that boundary; a
            # pool that merely warned on 2.10.2 would now produce nothing at all.
            i, barcode_side, immovable = r["reverse_oligo"].find(site), False, False
            while i >= 0:
                j = i + len(site)
                touches_bc = i < hi and j > lo
                within_bc = lo <= i and j <= hi
                if touches_bc and not within_bc:
                    barcode_side = True          # the barcode made it: a different one removes it
                elif not touches_bc:
                    immovable = True             # genomic, or against a constant handle
                i = r["reverse_oligo"].find(site, i + 1)
            genomic = immovable
            if barcode_side:
                raise LibraryError(
                    "%s has a %s site (%s) spanning its barcode and a neighbour. A "
                    "different barcode removes it, so it must not be shipped -- and "
                    "this is a bug: the generator is meant to reject such a draw."
                    % (r["candidate_id"], enzyme, site))
            if genomic:
                say("oligo-library: NOTE %s carries a %s site (%s) that no barcode can "
                    "remove -- it lies in the integrant's own genomic sequence, or "
                    "across its boundary with a constant handle. The insert is cloned "
                    "by Type IIS assembly, so check this one by hand."
                    % (r["candidate_id"], enzyme, site))


def header_text(flanks, fasta, scores_path, roster_path, rows, integrant_length,
                barcode_length, avoid, min_score, preset_name=None, five_prime="",
                umi_length=0, forward_tail="", reverse_head="", reverse_tail="",
                length_policy="variable",
                min_distance=DEFAULT_MIN_DISTANCE, gc_lo=DEFAULT_GC_LO,
                gc_hi=DEFAULT_GC_HI, max_homopolymer=DEFAULT_MAX_HOMOPOLYMER,
                adopted=0, n_reserved=0, ref_scores_path=None, ref_min=None):
    """The preconditions travel WITH the order."""
    alt = sum(1 for r in rows if r["allele"] == "alternative")
    out = []

    def line(t):
        out.append(t)

    line("# CRISPRme+ oligo library for a stand-in off-target assay.")
    line("# One row per SYNTHESISED MOLECULE.")
    line("#")
    line("# WHAT THIS IS FOR. ABSOLVE-seq does not amplify the genome: it synthesises")
    line("#   each candidate off-target as a short integrant, puts the set into")
    line("#   primary cells on a lentivirus with a UMI per molecule, edits, and")
    line("#   sequences. So a haplotype NOBODY CARRIES is as testable as one a cell")
    line("#   line already has -- the half of the problem a carrier roster cannot")
    line("#   reach. (Lin et al., bioRxiv 2024, doi:10.1101/2024.07.24.605019.)")
    line("#")
    line("#   Assay preset: %s%s" % (
        preset_name or "(none)",
        "  -- " + PRESETS[preset_name]["description"] if preset_name in PRESETS
        else ""))
    line("#   Shape AS USED (a flag may have overridden the preset):")
    line("#     oligo %d nt, barcode %d nt, UMI %d nt"
         % (integrant_length, barcode_length, umi_length))
    line("#     5' %s ... %s" % (five_prime or "(none)", forward_tail or "(none)"))
    line("#     rev %s ... %s" % (reverse_head or "(none)", reverse_tail or "(none)"))
    line("#   Source flanks: %s" % os.path.basename(flanks))
    line("#   Source sequences: %s" % os.path.basename(fasta))
    line("#   Scores: %s" % (os.path.basename(scores_path) if scores_path else "none"))
    line("#   Roster: %s" % (os.path.basename(roster_path) if roster_path else "none"))
    # THE REFERENCE GATE IS A PRECONDITION OF THE MEMBER LIST, so it belongs here. On
    # the delivered pool --ref-scores is worth 12 members; a header that said only
    # "Scores: none" left the one input that changed WHO IS IN THE POOL to travel by
    # email, which is what this block exists to prevent.
    line("#   Reference gate: %s"
         % ("%s, keeping a reference counterpart only where its own REFERENCE "
            "CRISPR-Bulge score > %g" % (os.path.basename(ref_scores_path), ref_min)
            if ref_scores_path else
            "OFF (no --ref-scores): only reference rows that BEAR the protospacer"))
    # The UNALIGNED are counted on their own: an unaligned nomination has no alignment
    # and no site, so it is nobody's counterpart, and folding it into the reference
    # count told a reader they had N internal controls when they had N-9.
    _unaligned = sum(1 for r in rows if r.get("target_found") == "unaligned")
    _ref = len(rows) - alt - _unaligned
    line("#   Members: %d (%d alternative-allele, %d reference%s)"
         % (len(rows), alt, _ref,
            ", %d unaligned (--extra-targets: no alignment, no site, not a reference "
            "counterpart)" % _unaligned if _unaligned else ""))
    if scores_path is None:
        line("#   The crispr_bulge and above_threshold columns are UNPOPULATED: no")
        line("#   --scores companion was given, so this file carries no per-member score.")
    line("#")
    # ONLY THE PAPER'S PRESET MAY CLAIM THE PAPER'S ARITHMETIC. --preset generic
    # supplies no geometry, and printing "the integrant is 0 nt -- 3 + 20 + 3 + 6"
    # under a heading reading THE GEOMETRY IS THE PAPER'S describes a pool that does
    # not exist, in the file a vendor is sent.
    # A PRESET THAT DECLARES A LENGTH IS NOT "not the paper's". Branching on 32 alone
    # made the CORRECT prime-editing pool -- 39 nt, deliberately, for the RTT homology
    # arm -- announce "this run did not use the paper's" and then recite 6 nt downstream,
    # under its own `Assay preset: absolve-seq-pe` line two inches above. The file a
    # vendor and a wet lab read contradicted itself, and the reason for the 39 appeared
    # in it nowhere.
    _declared = (PRESETS.get(preset_name) or {}).get("integrant_length")
    if integrant_length == DEFAULT_INTEGRANT_LENGTH:
        # 32 nt IS the paper's, however it was asked for -- by the preset, by the flag,
        # or by the library default. Branching on the preset alone lost this for a
        # caller that names none, which is how build() is reached from a test or a
        # script rather than from the CLI.
        line("# THE GEOMETRY IS THE PAPER'S, AND IT IS A FLAG. The integrant is %d nt --"
             % integrant_length)
        line("#   3 nt upstream + 20 nt protospacer + 3 nt PAM + 6 nt downstream, which")
        line("#   is extract-flanks' own default window. A different spacer or PAM")
        line("#   length changes it; re-cut the flanks and pass --integrant-length.")
    elif integrant_length and integrant_length == _declared:
        line("# THE GEOMETRY IS THE PRESET'S, AND IT IS A FLAG. The integrant is %d nt."
             % integrant_length)
        if True:
            line("#   %s" % (PRESETS[preset_name].get("description") or preset_name))
            line("#   Cut the flanks at the window this preset expects -- for")
            line("#   absolve-seq-pe that is `extract-flanks --preset prime-editing`")
            line("#   (3 nt upstream, 13 nt beyond the PAM, for a 10 nt RTT homology")
            line("#   arm plus 3 spare). The arm length is a property of YOUR pegRNA,")
            line("#   not of the site, so a longer arm needs a wider window and a")
            line("#   larger --integrant-length.")
    elif integrant_length:
        line("# THE GEOMETRY IS A FLAG, and this run declared its own: the nominal")
        line("#   integrant is %d nt, where the %s preset carries %s. It is whatever"
             % (integrant_length, preset_name or "(none)",
                "%d nt" % _declared if _declared else "none"))
        line("#   the extract-flanks window cut and --integrant-length declared.")
    else:
        line("# NO NOMINAL GEOMETRY WAS DECLARED (--integrant-length was not given, and")
        line("#   the preset supplies none). Integrants are whatever the flanks file")
        line("#   holds, and no length was checked -- the lengths actually present are")
        line("#   listed above. Pass --integrant-length to have that checked.")
    line("#")
    line("# REFERENCE AND ALTERNATIVE ARE BOTH HERE where the run produced both. The")
    line("#   paper's point is testing them in parallel: the same editor, the same")
    line("#   pool, one differing base. A library of alternatives alone has no")
    line("#   internal control.")
    line("#")
    line("# BARCODES ARE DERIVED, NOT COUNTED. Each is a function of the candidate's")
    line("#   own identity, so re-generating this library gives the same candidate the")
    line("#   same barcode -- a counter would silently relabel everything on the")
    line("#   second order and orphan the first run's data. They are %d nt, pairwise"
         % barcode_length)
    line("#   Hamming distance >= %d (so a read with up to %d substitution%s still"
         % (min_distance, (min_distance - 1) // 2,
            "" if (min_distance - 1) // 2 == 1 else "s"))
    line("#   resolves to one member), GC in [%.2f, %.2f], no homopolymer run over %d,"
         % (gc_lo, gc_hi, max_homopolymer))
    line("#   and free of %s on EITHER strand."
         % ", ".join("%s (%s)" % (k, v) for k, v in sorted(avoid.items())))
    line("#   THE LAST TWO ARE CHECKED IN CONTEXT, not on the barcode alone: a barcode")
    line("#   is ordered between the target and a constant handle, and a run or a site")
    line("#   that forms ACROSS either of those junctions is the barcode's to avoid.")
    line("#   Checking the barcode by itself left a delivered pool with 91 over-long")
    line("#   runs at its junctions and one BsmBI site, all of which a different")
    line("#   barcode removes. A run lying WHOLLY inside an integrant is the genome's")
    line("#   own and is left alone.")
    line("#   Those sites are avoided because the insert is cloned at BsmBI by Type")
    line("#   IIS Golden Gate assembly: a barcode containing one cuts the insert it")
    line("#   labels, and a site on the reverse strand is the same enzyme. The BsmBI")
    line("#   recognition sites and 4 nt cloning overhangs are added by the OUTER PCR")
    line("#   PRIMERS and are deliberately NOT in these oligos.")
    # AFTER that paragraph, not inside it. Inserted between "Those sites" and the
    # sentence it refers back to, this block left the antecedent fifteen lines away.
    if adopted:
        line("#")
        line("#   %d MEMBER(S) KEPT A BARCODE FROM AN ALREADY-ORDERED POOL" % adopted)
        line("#   (--reserve-barcodes), so this pool extends that one rather than")
        line("#   competing with it: a molecule in both carries one barcode, and every")
        line("#   new barcode is >= %d from all %d reserved. Those members' barcodes"
             % (min_distance, n_reserved))
        line("#   are therefore NOT a function of this run's inputs; they are whatever")
        line("#   the earlier order fixed, and each one says so in its notes column.")
    line("#")
    line("# LENGTH POLICY: %s." % length_policy)
    line("#   An indel or a bulge MOVES the target span, so a haplotype's oligo is")
    line("#   legitimately not the nominal length. 'variable' keeps every candidate")
    line("#   and the pool is MIXED-LENGTH; 'drop' keeps the pool uniform and loses")
    line("#   those candidates; 'pad' keeps the pool uniform AND keeps the short")
    line("#   candidates, extending them with filler that is NOT genomic and is")
    line("#   recorded per row in pad_added -- a candidate LONGER than nominal still")
    line("#   cannot be padded and is dropped. Which is")
    line("#   right is a property of your vector, not of this file.")
    line("#")
    line("# DEDUPLICATED BY SEQUENCE. Two candidates with the identical integrant are")
    line("#   one molecule in the pool, and the read IS the sequence, so they could")
    line("#   not be told apart. Every site a shared integrant stands for is in notes.")
    line("#")
    if min_score is not None:
        line("# FILTERED at crispr_bulge >= %g. The paper selected on CFD >= 0.4; this"
             % min_score)
        line("#   run used the CRISPR-Bulge axis. An operating point is NOT a")
        line("#   safe/unsafe line -- see the per-haplotype companion's header for the")
        line("#   interval it carries. REFERENCE counterparts are not filtered on this")
        line("#   axis: the score table is keyed on a variant set, so a reference row")
        line("#   has none, and the reference gate above is what judges them.")
        line("#")
    line("# forward_oligo CARRIES N x UMI, not a sequence to order literally: the Ns")
    line("#   are the degenerate positions your synthesis specifies. reverse_oligo is")
    line("#   written out in full, integrant reverse-complemented, barcode PAM-distal.")
    line("#")
    # UNITS AND DENOMINATORS, because a column of bare numbers invites the wrong one.
    line("# COLUMN CONVENTIONS")
    line("#   target_start  1-BASED, as extract-flanks writes it. The integrated table's")
    line("#     Start_coordinate_(...) is 0-BASED; joining the two naively misses every")
    line("#     row. (--ref-scores handles both; your own join will not.)")
    line("#   n_carriers    SAMPLES in the panel the search was run against, not")
    line("#     chromosomes and not a frequency. There is no denominator on the row:")
    line("#     take it from the panel's own sample list.")
    line("#   allele        reference | alternative | unspecified. `unspecified` is an")
    line("#     --extra-targets nomination: no alignment, so it is neither.")
    line("#   notes         carries ALREADY-ORDERED where --reserve-barcodes pinned the")
    line("#     barcode, and `; also <chrom>:<start>(<allele>)` for every other site a")
    line("#     collapsed molecule stands for.")
    line("#")
    line("# WHAT THIS FILE DOES NOT KNOW: your vector, your synthesis vendor's length")
    line("#   and complexity limits, and whether any integrant's own genomic sequence")
    line("#   carries a cloning site (noted on stderr where it does). Check those")
    line("#   before ordering.")
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(
        description="A synthesis-ready ABSOLVE-seq stand-in library from a CRISPRme+ "
                    "flanking run.",
        epilog="NEXT: audit the pool before you order it --\n"
               "  python3 scripts/oligo_library_check.py <the --out file> "
               "[--ref-scores <the run's integrated_results.tsv>] "
               "[--reserved <a pool already ordered>]\n"
               "It reads only the delivered file, so it audits a pool from any tool, and "
               "exits 1 if a required check fails.\n"
               "The flanks come from `crisprme.py extract-flanks`, whose --preset must "
               "match this one's: `oligo` with --preset absolve-seq, `prime-editing` "
               "with --preset absolve-seq-pe. A mismatch is refused.\n"
               "Worked end to end: docs/OLIGO_POOL_VIGNETTE.md",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--preset", default=DEFAULT_PRESET, choices=sorted(PRESETS),
                   help="the assay's oligo shape (default %s: %s). 'generic' assumes "
                        "nothing. Any individual value below overrides the preset."
                        % (DEFAULT_PRESET, PRESETS[DEFAULT_PRESET]["description"]))
    p.add_argument("--list-presets", action="store_true",
                   help="print the known assay presets and exit")
    p.add_argument("--flanks", required=False, help="an extract-flanks .tsv")
    p.add_argument("--fasta", required=False,
                   help="its companion .fa -- the TSV names the sequences, the FASTA "
                        "holds them, and both are needed")
    p.add_argument("--out", required=False, help="the library .tsv to write")
    # WHAT TO RUN NEXT. The chain was only traversable in reverse: the auditor names the
    # builder, the builder named nothing, so a pool could be ordered without anyone
    # learning that a check for it exists.
    p.add_argument("--vendor-csv", default=None,
                   help="ALSO write the order itself: Name,Sequence,Length_nt, one row "
                        "per member, the sequence being reverse_oligo. This is the file "
                        "a synthesis vendor takes. The universal forward oligo is NOT in "
                        "it -- it is one primer for the whole pool, and listing it per "
                        "member would order it N times.")
    p.add_argument("--scores", default=None,
                   help="a scripts/haplotype_scores.py companion, to carry each "
                        "candidate's CRISPR-Bulge score and enable --min-score")
    p.add_argument("--roster", default=None,
                   help="a scripts/carrier_roster.py file, to mark which candidates "
                        "ALSO have a buyable carrier -- those can be tested by "
                        "amplicon sequencing instead, which this assay does not need")
    p.add_argument("--min-score", type=float, default=None,
                   help="drop candidates below this CRISPR-Bulge score. The paper "
                        "selected on CFD >= 0.4; there is no default here, because a "
                        "threshold is an experimental choice and the operating point "
                        "is not a safe/unsafe line.")
    p.add_argument("--integrant-length", type=int, default=None,
                   help="the NOMINAL integrant length (default %d: 3 + 20 + 3 + 6, "
                        "the paper's). Candidates differing from it are reported and "
                        "KEPT -- an indel or bulge legitimately moves the span."
                        % DEFAULT_INTEGRANT_LENGTH)
    p.add_argument("--length-policy", default="variable",
                   choices=("variable", "drop", "pad"),
                   help="what to do with a candidate whose oligo is not "
                        "--integrant-length, which an indel or bulge makes common "
                        "(127 of 236 on the delivered pool). 'variable' "
                        "(default) keeps every one, giving a MIXED-LENGTH pool. "
                        "'drop' keeps the pool uniform and loses those candidates. "
                        "'pad' gives a uniform pool AND keeps the SHORT candidates, by "
                        "extending them with --pad-with, which is NOT genomic sequence "
                        "and is recorded in the pad_added column; a candidate LONGER "
                        "than the nominal length cannot be padded and is still dropped "
                        "(on the delivered run: 236 members under 'variable', 147 under "
                        "'pad', 118 under 'drop'). Which one is right is a property of "
                        "your vector, so there is no safe default beyond keeping "
                        "everything and saying so.")
    p.add_argument("--pad-with", default="A",
                   help="the filler --length-policy pad uses (default A). It is "
                        "written symmetrically around the oligo and is never "
                        "presented as genomic.")
    p.add_argument("--barcode-length", type=int, default=None,
                   help="per-candidate barcode (default %d -- the wet lab's, raised "
                        "from the paper's 9 for this panel)" % DEFAULT_BARCODE_LENGTH)
    p.add_argument("--umi-length", type=int, default=None,
                   help="UMI length in the forward oligo (default %d, the paper's)"
                        % DEFAULT_UMI_LENGTH)
    p.add_argument("--five-prime", default=None)
    p.add_argument("--forward-tail", default=None)
    p.add_argument("--reverse-head", default=None)
    p.add_argument("--reverse-tail", default=None)
    p.add_argument("--extra-targets", default=None, metavar="TSV/CSV",
                   help="targets with NO alignment behind them, supplied as id + "
                        "sequence -- e.g. the 40-41 nt Caliper-GW nominations, which "
                        "have no PAM to orient on and no CRISPR-Bulge score. They are "
                        "carried as given, share the barcode space, and are marked "
                        "target_found=unaligned.")
    p.add_argument("--ref-scores", default=None, metavar="TSV",
                   help="a table carrying the REFERENCE alignment's CRISPR-Bulge "
                        "score -- the report's top1000.tsv or the run's "
                        "integrated_results.tsv. Without it, reference members are "
                        "kept unconditionally and the header says the gate did not "
                        "run.")
    p.add_argument("--ref-min-score", type=float, default=DEFAULT_REF_MIN_SCORE,
                   help="a reference counterpart is kept only where the REFERENCE "
                        "alignment scores above this (default %g); 0 keeps every one "
                        "the --ref-scores table nominates at all. Only meaningful WITH "
                        "--ref-scores: with no table there is nothing to judge a "
                        "non-bearing reference row by, and it is skipped (unless "
                        "--include-non-bearing). The headline score cannot be used: it "
                        "is max(ALT, REF) and would pass a site on its variant "
                        "alignment. The on-target is exempt -- it is a control."
                        % DEFAULT_REF_MIN_SCORE)
    p.add_argument("--reserve-barcodes", action="append", default=None,
                   metavar="POOL",
                   help="a pool that is already ordered, whose barcodes this run must "
                        "not reuse and must stay --min-distance away from. A molecule "
                        "present in both keeps the barcode it was ordered under, so "
                        "the two pools can be sequenced together and their reads "
                        "demultiplexed against one map. Accepts this tool's own TSV "
                        "or a vendor order (Name,Sequence CSV, or FASTA) in the "
                        "assay's geometry. Repeatable.")
    p.add_argument("--min-distance", type=int, default=None,
                   help="minimum pairwise Hamming distance between target barcodes "
                        "(default %d). It corrects (d-1)//2 read errors: 3 corrects "
                        "one, 5 corrects two. This is what sets the barcode length."
                        % DEFAULT_MIN_DISTANCE)
    p.add_argument("--gc-bounds", default=None, metavar="LO,HI",
                   help="GC fraction a target barcode must fall in (default %.2f,%.2f)"
                        % (DEFAULT_GC_LO, DEFAULT_GC_HI))
    p.add_argument("--max-homopolymer", type=int, default=None,
                   help="longest run of one base allowed in a target barcode "
                        "(default %d)" % DEFAULT_MAX_HOMOPOLYMER)
    p.add_argument("--avoid", default=None,
                   help="restriction sites a generated barcode must not contain, as "
                        "NAME=SEQ pairs. This REPLACES the default set (the vector's "
                        "cloning sites: %s) rather than adding to it, so list every "
                        "site you want avoided; what was used is written into the "
                        "pool's header."
                        % ", ".join(sorted(DEFAULT_AVOID)))
    p.add_argument("--include-non-bearing", action="store_true",
                   help="also emit stand-ins for haplotypes that do NOT contain the "
                        "protospacer+PAM. They cannot be edited, so they measure "
                        "nothing; off by default. It also keeps a non-bearing "
                        "REFERENCE row that no --ref-scores table can judge -- the "
                        "reference counterpart at a variant-created site legitimately "
                        "spells something else, which is the fact it exists to measure.")
    args = p.parse_args(argv)

    if args.list_presets:
        for name in sorted(PRESETS):
            cfg = PRESETS[name]
            print("%s  -- %s" % (name, cfg["description"]))
            for k in ("integrant_length", "barcode_length", "umi_length",
                      "five_prime", "forward_tail", "reverse_head", "reverse_tail"):
                print("    %-18s %r" % (k, cfg[k]))
            print("    %-18s %s" % ("avoid",
                                    ", ".join("%s=%s" % kv
                                              for kv in sorted(cfg["avoid"].items()))
                                    or "(none)"))
        return 0
    missing = [n for n in ("flanks", "fasta", "out") if not getattr(args, n)]
    if missing:
        p.error("the following are required: %s"
                % ", ".join("--" + n for n in missing))

    # THE PRESET IS THE FLOOR, A FLAG IS THE OVERRIDE. Resolving it here, once, keeps
    # "what did this run actually use" answerable -- it is written into the header.
    preset = PRESETS[args.preset]
    def pick(flag_value, key):
        return preset[key] if flag_value is None else flag_value

    avoid_spec = args.avoid
    avoid = {}
    if avoid_spec is None:
        avoid = dict(preset["avoid"])
    for pair in (avoid_spec or "").split(","):
        pair = pair.strip()
        if not pair:
            continue
        if "=" not in pair:
            print("Error: --avoid wants NAME=SEQ pairs, got %r" % pair, file=sys.stderr)
            return 2
        k, v = pair.split("=", 1)
        avoid[k.strip()] = v.strip().upper()

    gc_lo = pick(None, "gc_lo")
    gc_hi = pick(None, "gc_hi")
    if args.gc_bounds:
        try:
            lo_s, hi_s = args.gc_bounds.split(",")
            gc_lo, gc_hi = float(lo_s), float(hi_s)
        except ValueError:
            print("Error: --gc-bounds wants LO,HI as fractions, e.g. 0.40,0.60, "
                  "got %r" % args.gc_bounds, file=sys.stderr)
            return 2
        if not 0.0 <= gc_lo <= gc_hi <= 1.0:
            print("Error: --gc-bounds needs 0 <= LO <= HI <= 1, got %r"
                  % args.gc_bounds, file=sys.stderr)
            return 2

    try:
        build(args.flanks, args.fasta, args.out, scores_path=args.scores,
              roster_path=args.roster,
              integrant_length=pick(args.integrant_length, "integrant_length"),
              barcode_length=pick(args.barcode_length, "barcode_length"),
              five_prime=pick(args.five_prime, "five_prime"),
              umi_length=pick(args.umi_length, "umi_length"),
              forward_tail=pick(args.forward_tail, "forward_tail"),
              reverse_head=pick(args.reverse_head, "reverse_head"),
              reverse_tail=pick(args.reverse_tail, "reverse_tail"),
              avoid=avoid, min_score=args.min_score,
              bearing_only=not args.include_non_bearing,
              length_policy=args.length_policy, pad_with=args.pad_with,
              preset_name=args.preset,
              min_distance=pick(args.min_distance, "min_distance"),
              gc_lo=gc_lo, gc_hi=gc_hi,
              max_homopolymer=pick(args.max_homopolymer, "max_homopolymer"),
              ref_scores_path=args.ref_scores, ref_min_score=args.ref_min_score,
              reserve_paths=args.reserve_barcodes,
              extra_targets_path=args.extra_targets,
              vendor_csv=args.vendor_csv)
    except LibraryError as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
