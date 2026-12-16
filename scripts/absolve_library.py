#!/usr/bin/env python3
"""A synthesis-ready ABSOLVE-seq stand-in library, from a CRISPRme+ run.

WHAT ABSOLVE-SEQ NEEDS. Assessment By Stand-in Off-target LentiViral Ensemble with
sequencing (Lin et al., bioRxiv 2024, doi:10.1101/2024.07.24.605019) does not amplify
the genome: it SYNTHESISES each candidate off-target as a short "integrant", puts the
whole set into primary cells on a lentivirus with a UMI per molecule, edits, and
sequences. So the deliverable is an oligo pool, not primers and not cell lines -- and
because the stand-in carries whatever sequence you give it, a haplotype NOBODY CARRIES
can be tested just as easily as one a cell line already has. That is the half of the
validation problem a carrier roster cannot reach.

THE GEOMETRY IS ALREADY OURS. The paper's integrant is 32 nt: 3 nt upstream of the
protospacer, the 20 nt protospacer, the 3 nt PAM, 6 nt downstream -- "for a total of
32 nt". ``extract-flanks`` defaults to exactly that (DEFAULT_UPSTREAM = 3,
DEFAULT_DOWNSTREAM = 6; the README calls it "3 + 23 + 6"). So this reads a normal
flanking run and assembles the library around it rather than recomputing any biology.

EVERY NUMBER HERE IS A FLAG. The paper's values are the defaults and are cited where
they are used, but a 21 nt spacer, a 4 nt PAM, a different barcode length or a
different vector all change them -- and the shape of the oligo is a property of YOUR
cloning strategy, not of this tool. Nothing is hard-coded that a different experiment
would need to change.

    python3 scripts/absolve_library.py --flanks run_flanks.tsv --fasta run_flanks.fa \
            --out library.tsv

Add ``--scores`` to rank and cut by CRISPR-Bulge, and ``--roster`` to mark which
candidates ALSO have a buyable carrier, so the two assays can be divided between them.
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
# The paper's values. Defaults, every one overridable -- see the module docstring.

# Methods: the forward oligo's 5' handle, then the UMI.
DEFAULT_FIVE_PRIME = "CTACACGACGCTCTTCCGATCT"
DEFAULT_UMI_LENGTH = 16
# Methods: the fixed 3' segment of the forward oligo.
DEFAULT_FORWARD_TAIL = "CCAACCTCATAGAACACTCATCC"
# Methods: the reverse oligo's 5' handle, and its fixed 3' segment.
DEFAULT_REVERSE_HEAD = "AGACGTGTGCTCTTCCGATCT"
DEFAULT_REVERSE_TAIL = "GGATGAGTGTTCTATGAGGTTGG"
# Methods: a 9 nt per-candidate barcode, PAM-distal in the reverse oligo.
DEFAULT_BARCODE_LENGTH = 9
# Results: 3 + 20 + 3 + 6.
DEFAULT_INTEGRANT_LENGTH = 32

# The insert is cloned into the vector's BsmBI site by Gibson assembly, and
# Supplementary Figure 1 names XhoI as well. A GENERATED BARCODE CONTAINING ONE OF
# THESE WOULD CUT THE INSERT IT IS MEANT TO LABEL -- the paper does not say to avoid
# them because the paper did not generate barcodes programmatically. We do, so we must.
DEFAULT_AVOID = {
    "BsmBI": "CGTCTC",
    "XhoI": "CTCGAG",
}

_DNA = re.compile(r"^[ACGTN]+$")

COLUMNS = [
    "candidate_id", "allele", "barcode",
    "integrant", "integrant_length",
    "forward_oligo", "reverse_oligo",
    "chrom", "target_start", "target_strand", "guide",
    "variants", "haplotype", "target_found",
    "crispr_bulge", "above_threshold",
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


def barcodes(n, length, avoid, seed_names):
    """``n`` distinct barcodes of ``length``, deterministic and free of ``avoid``.

    DETERMINISTIC ON PURPOSE: the same library re-generated must give the same barcode
    to the same candidate, or a second synthesis order silently relabels everything and
    the first run's sequencing data can no longer be matched to it. The barcode is
    derived from the candidate's own identity, not from a counter or a random source.

    Collisions are resolved by extending the derivation, never by falling back to a
    counter, so the mapping stays a pure function of the candidate.
    """
    import hashlib

    alphabet = "ACGT"
    used, out = set(), []
    for name in seed_names:
        bc = None
        for salt in range(1 << 20):
            h = hashlib.sha256(("%s|%d" % (name, salt)).encode("utf-8")).digest()
            cand = "".join(alphabet[b & 3] for b in h[:length])
            if cand in used:
                continue
            if any(site in cand for site in avoid.values()):
                continue
            if _homopolymer(cand) > 4:
                continue      # a long run misreads and mis-synthesises
            bc = cand
            break
        if bc is None:
            raise LibraryError(
                "could not find a %d nt barcode for %r that is unique, free of %s and "
                "without a homopolymer run over 4. Raise --barcode-length."
                % (length, name, "/".join(sorted(avoid))))
        used.add(bc)
        out.append(bc)
    return out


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
          avoid=None, min_score=None, bearing_only=True, enforce_length=False,
          log=None):
    """Write the library. Returns ``(n_members, n_sites)``."""
    say = log or (lambda m: print(m, file=sys.stderr))
    avoid = DEFAULT_AVOID if avoid is None else avoid

    seqs = read_fasta(fasta)
    say("absolve-library: %d sequence(s) from %s"
        % (len(seqs), os.path.basename(fasta)))
    scores = load_scores(scores_path)
    orderable = load_roster_carriers(roster_path)
    if roster_path:
        say("absolve-library: %d haplotype(s) have an orderable carrier, per %s -- "
            "those can ALSO be tested by amplicon sequencing on a real line, which "
            "this assay does not require" % (len(orderable),
                                             os.path.basename(roster_path)))

    members, sites, skipped = [], set(), collections.Counter()
    off_length = collections.Counter()
    for rec in read_tsv(flanks):
        found = (rec.get("target_found") or "").strip().lower()
        if bearing_only and found != "yes":
            # A stand-in for a sequence that does NOT contain the protospacer+PAM
            # cannot be edited, so it measures nothing. 54% of carrier entries on a
            # delivered run sit on such rows.
            skipped["does-not-bear-the-target"] += 1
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
        if integrant_length and len(seq) != integrant_length:
            # KEPT UNLESS ASKED OTHERWISE. An indel or a bulge MOVES the target span,
            # so a haplotype's integrant is legitimately not the nominal length: on
            # the delivered run 167 of 235 target-bearing candidates are 26..36 nt
            # rather than 32. Dropping them by default discarded 71% of the library
            # silently -- and they are exactly the candidates an indel-aware tool
            # exists to surface. The distribution is reported; --enforce-length makes
            # it a filter, which is a vector decision, not ours.
            off_length[len(seq)] += 1
            if enforce_length:
                skipped["length-%d-not-%d" % (len(seq), integrant_length)] += 1
                continue

        chrom = rec.get("chrom", "")
        variants = rec.get("variants", "")
        key = (chrom, _norm_variants(variants))
        srow = scores.get(key) or {}
        if min_score is not None:
            try:
                if float(srow.get("crispr_bulge", "nan")) < min_score:
                    skipped["below-min-score"] += 1
                    continue
            except (TypeError, ValueError):
                skipped["no-score-to-compare"] += 1
                continue

        hap = rec.get("haplotype", "") or "-"
        allele = "reference" if hap.lower() in ("ref", "reference") else "alternative"
        sites.add((chrom, rec.get("target_start", ""), rec.get("target_strand", ""),
                   rec.get("guide", "")))
        members.append({
            "allele": allele,
            "integrant": seq,
            "integrant_length": str(len(seq)),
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
            "n_carriers": rec.get("n_carriers", "") or "0",
            "has_orderable_carrier": "yes" if key in orderable else (
                "no" if roster_path else "unknown(no-roster)"),
            "row_id": rec.get("row_id", "") or "-",
            "fasta_id": fid,
            "notes": rec.get("notes", "") or "-",
        })

    for reason, n in sorted(skipped.items()):
        say("absolve-library: skipped %d candidate(s): %s" % (n, reason))
    if off_length:
        total = sum(off_length.values())
        say("absolve-library: %d candidate(s) are not %d nt (%s). An indel or a bulge "
            "MOVES the target span, so this is the genome, not an error -- and these "
            "are the candidates an indel-aware tool exists to surface. They are %s. "
            "Check your vector tolerates a mixed-length pool, or pass "
            "--enforce-length to drop them."
            % (total, integrant_length,
               ", ".join("%dnt=%d" % kv for kv in sorted(off_length.items())),
               "DROPPED (--enforce-length)" if enforce_length else "KEPT"))

    if not members:
        raise LibraryError(
            "no candidate survived: %s. An empty library reads as 'there is nothing "
            "worth testing', which is a claim this file cannot make -- it only knows "
            "that nothing in %s met the filters."
            % (", ".join("%s=%d" % kv for kv in sorted(skipped.items())) or "none read",
               os.path.basename(flanks)))

    # DEDUPLICATED BY SEQUENCE. Two candidates with the identical integrant are one
    # molecule in the pool: synthesising both wastes a slot and makes the two
    # indistinguishable in the sequencing data, since the read IS the sequence.
    by_seq = collections.OrderedDict()
    for m in members:
        by_seq.setdefault(m["integrant"], []).append(m)
    dupes = sum(len(v) - 1 for v in by_seq.values())
    if dupes:
        say("absolve-library: %d candidate(s) share an integrant with another and are "
            "written once, with every site they stand for named in notes -- the read "
            "IS the sequence, so two identical molecules cannot be told apart" % dupes)

    rows = []
    names = []
    for seq, group in by_seq.items():
        first = dict(group[0])
        if len(group) > 1:
            extra = "; also " + ", ".join(
                "%s:%s" % (g["chrom"], g["target_start"]) for g in group[1:])
            first["notes"] = (first["notes"] if first["notes"] != "-" else "") + extra
        names.append("%s:%s:%s:%s" % (first["chrom"], first["target_start"],
                                      first["allele"], first["variants"]))
        rows.append(first)

    for row, bc in zip(rows, barcodes(len(rows), barcode_length, avoid, names)):
        row["barcode"] = bc
        row["candidate_id"] = "%s_%s_%s" % (row["chrom"], row["target_start"],
                                            "alt" if row["allele"] == "alternative"
                                            else "ref")
        row["forward_oligo"] = "%s%s%s" % (five_prime, "N" * umi_length, forward_tail)
        row["reverse_oligo"] = "%s%s%s%s" % (reverse_head, _revcomp(row["integrant"]),
                                             bc, reverse_tail)

    _check(rows, avoid, say)

    with io.open(out_path, "w", encoding="utf-8", newline="") as out:
        out.write(header_text(flanks, fasta, scores_path, roster_path, rows,
                              integrant_length, barcode_length, avoid, min_score))
        writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore",
                                quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    say("absolve-library: %d member(s) over %d site(s) -> %s"
        % (len(rows), len(sites), out_path))
    return len(rows), len(sites)


def _revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _check(rows, avoid, say):
    """Everything that would cost a synthesis order, checked before it is placed."""
    seen = {}
    for r in rows:
        if r["barcode"] in seen:
            raise LibraryError(
                "barcode %s is on both %s and %s. Two members sharing a barcode cannot "
                "be told apart in the sequencing data."
                % (r["barcode"], seen[r["barcode"]], r["candidate_id"]))
        seen[r["barcode"]] = r["candidate_id"]
    lengths = set(len(r["integrant"]) for r in rows)
    if len(lengths) > 1:
        say("absolve-library: WARNING the integrants are not all one length (%s). A "
            "pool of mixed lengths is synthesisable but the vector geometry and the "
            "read layout assume one; check this is deliberate."
            % ", ".join(str(x) for x in sorted(lengths)))
    for r in rows:
        for enzyme, site in avoid.items():
            if site in r["reverse_oligo"]:
                # The barcode is generated clear of these; a GENOMIC integrant can
                # still carry one, and that is the experimenter's call, not ours.
                say("absolve-library: NOTE %s carries a %s site (%s) in its genomic "
                    "integrant. The insert is cloned at BsmBI, so check this one by "
                    "hand." % (r["candidate_id"], enzyme, site))


def header_text(flanks, fasta, scores_path, roster_path, rows, integrant_length,
                barcode_length, avoid, min_score):
    """The preconditions travel WITH the order."""
    alt = sum(1 for r in rows if r["allele"] == "alternative")
    out = []

    def line(t):
        out.append(t)

    line("# CRISPRme+ ABSOLVE-seq stand-in library. One row per SYNTHESISED MOLECULE.")
    line("#")
    line("# WHAT THIS IS FOR. ABSOLVE-seq does not amplify the genome: it synthesises")
    line("#   each candidate off-target as a short integrant, puts the set into")
    line("#   primary cells on a lentivirus with a UMI per molecule, edits, and")
    line("#   sequences. So a haplotype NOBODY CARRIES is as testable as one a cell")
    line("#   line already has -- the half of the problem a carrier roster cannot")
    line("#   reach. (Lin et al., bioRxiv 2024, doi:10.1101/2024.07.24.605019.)")
    line("#")
    line("#   Source flanks: %s" % os.path.basename(flanks))
    line("#   Source sequences: %s" % os.path.basename(fasta))
    line("#   Scores: %s" % (os.path.basename(scores_path) if scores_path else "none"))
    line("#   Roster: %s" % (os.path.basename(roster_path) if roster_path else "none"))
    line("#   Members: %d (%d alternative-allele, %d reference)"
         % (len(rows), alt, len(rows) - alt))
    line("#")
    line("# THE GEOMETRY IS THE PAPER'S, AND IT IS A FLAG. The integrant is %d nt --"
         % integrant_length)
    line("#   3 nt upstream + 20 nt protospacer + 3 nt PAM + 6 nt downstream, which is")
    line("#   extract-flanks' own default window. A different spacer or PAM length")
    line("#   changes it; re-cut the flanks and pass --integrant-length.")
    line("#")
    line("# REFERENCE AND ALTERNATIVE ARE BOTH HERE where the run produced both. The")
    line("#   paper's point is testing them in parallel: the same editor, the same")
    line("#   pool, one differing base. A library of alternatives alone has no")
    line("#   internal control.")
    line("#")
    line("# BARCODES ARE DERIVED, NOT COUNTED. Each is a function of the candidate's")
    line("#   own identity, so re-generating this library gives the same candidate the")
    line("#   same barcode -- a counter would silently relabel everything on the")
    line("#   second order and orphan the first run's data. They are %d nt, free of"
         % barcode_length)
    line("#   %s, and carry no homopolymer run over 4."
         % ", ".join("%s (%s)" % (k, v) for k, v in sorted(avoid.items())))
    line("#   Those sites are avoided because the insert is cloned at BsmBI: a barcode")
    line("#   containing one would cut the insert it labels.")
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
        line("#   interval it carries.")
        line("#")
    line("# forward_oligo CARRIES N x UMI, not a sequence to order literally: the Ns")
    line("#   are the degenerate positions your synthesis specifies. reverse_oligo is")
    line("#   written out in full, integrant reverse-complemented, barcode PAM-distal.")
    line("#")
    line("# WHAT THIS FILE DOES NOT KNOW: your vector, your synthesis vendor's length")
    line("#   and complexity limits, and whether any integrant's own genomic sequence")
    line("#   carries a cloning site (noted on stderr where it does). Check those")
    line("#   before ordering.")
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(
        description="A synthesis-ready ABSOLVE-seq stand-in library from a CRISPRme+ "
                    "flanking run.")
    p.add_argument("--flanks", required=True, help="an extract-flanks .tsv")
    p.add_argument("--fasta", required=True,
                   help="its companion .fa -- the TSV names the sequences, the FASTA "
                        "holds them, and both are needed")
    p.add_argument("--out", required=True, help="the library .tsv to write")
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
    p.add_argument("--integrant-length", type=int, default=DEFAULT_INTEGRANT_LENGTH,
                   help="the NOMINAL integrant length (default %d: 3 + 20 + 3 + 6, "
                        "the paper's). Candidates differing from it are reported and "
                        "KEPT -- an indel or bulge legitimately moves the span."
                        % DEFAULT_INTEGRANT_LENGTH)
    p.add_argument("--enforce-length", action="store_true",
                   help="drop candidates that are not --integrant-length. On a real "
                        "run this removes most indel-bearing haplotypes (167 of 235 "
                        "on the delivered shortlist), so it is off by default.")
    p.add_argument("--barcode-length", type=int, default=DEFAULT_BARCODE_LENGTH,
                   help="per-candidate barcode (default %d, the paper's)"
                        % DEFAULT_BARCODE_LENGTH)
    p.add_argument("--umi-length", type=int, default=DEFAULT_UMI_LENGTH,
                   help="UMI length in the forward oligo (default %d, the paper's)"
                        % DEFAULT_UMI_LENGTH)
    p.add_argument("--five-prime", default=DEFAULT_FIVE_PRIME)
    p.add_argument("--forward-tail", default=DEFAULT_FORWARD_TAIL)
    p.add_argument("--reverse-head", default=DEFAULT_REVERSE_HEAD)
    p.add_argument("--reverse-tail", default=DEFAULT_REVERSE_TAIL)
    p.add_argument("--avoid", default=",".join("%s=%s" % kv
                                               for kv in sorted(DEFAULT_AVOID.items())),
                   help="restriction sites a generated barcode must not contain, as "
                        "NAME=SEQ pairs. Default: the vector's cloning sites.")
    p.add_argument("--include-non-bearing", action="store_true",
                   help="also emit stand-ins for haplotypes that do NOT contain the "
                        "protospacer+PAM. They cannot be edited, so they measure "
                        "nothing; off by default.")
    args = p.parse_args(argv)

    avoid = {}
    for pair in (args.avoid or "").split(","):
        pair = pair.strip()
        if not pair:
            continue
        if "=" not in pair:
            print("Error: --avoid wants NAME=SEQ pairs, got %r" % pair, file=sys.stderr)
            return 2
        k, v = pair.split("=", 1)
        avoid[k.strip()] = v.strip().upper()

    try:
        build(args.flanks, args.fasta, args.out, scores_path=args.scores,
              roster_path=args.roster, integrant_length=args.integrant_length,
              barcode_length=args.barcode_length, five_prime=args.five_prime,
              umi_length=args.umi_length, forward_tail=args.forward_tail,
              reverse_head=args.reverse_head, reverse_tail=args.reverse_tail,
              avoid=avoid, min_score=args.min_score,
              bearing_only=not args.include_non_bearing,
              enforce_length=args.enforce_length)
    except LibraryError as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
