#!/usr/bin/env python3
"""Does an oligo pool meet the assay's stated spec? One command, one table, exit 1 if not.

    python3 oligo_library_check.py POOL [--ref-scores REF.tsv] [--reserved ORDERED_POOL]

WHY THIS EXISTS. ``oligo_library.py`` builds a pool; this reads one back and checks it,
item by item, against what the wet lab actually asked for -- so a pool can be audited
without trusting the tool that made it, and a pool from ANOTHER tool can be audited at
all. It is how four defects in ``oligo_library.py`` were found: an independently designed
pool scored 18/18 here and ours scored 18/21, and the three it failed were real.

It reads only the delivered file. Nothing is taken on trust, including this project's own
output: every number is recomputed from the sequences.

Accepts this tool's TSV, or a vendor order (Name,Sequence CSV, or FASTA) in the assay's
geometry -- in which case the barcode and target are recovered by position and the
geometry is verified first, so a record of another shape is refused rather than
mis-sliced. The spec below is ABSOLVE-seq's (Lin et al., bioRxiv 2024,
doi:10.1101/2024.07.24.605019) with the wet lab's own amendments; an assay with a
different one needs its constants changed, and they are all at the top of this file.

Exit status is 0 if every REQUIRED check passes, 1 otherwise. Checks marked INFO never
fail the run -- they are the ones where the honest answer is a number, not a verdict.
"""
import argparse, csv, io, itertools, os, re, sys
from collections import Counter, defaultdict

# ---- the assay's fixed parts (Lin et al. 2024 + the lab's confirmations) ----
# Change these, and nothing else, for another assay.
FWD_HANDLE = "AGACGTGTGCTCTTCCGATCT"       # 21 nt, 5' of the ordered reverse oligo
REV_HANDLE = "GGATGAGTGTTCTATGAGGTTGG"     # 23 nt, 3' of it
CONSTANT   = "CCAACCTCATAGAACACTCATCC"     # sense/R1 constant; rc == REV_HANDLE
FWD_INNER  = "CTACACGACGCTCTTCCGATCT"      # universal forward oligo, ordered separately
UMI_LEN    = 16
BC_LEN     = 14
MIN_HAM    = 5
GC_LO, GC_HI = 0.40, 0.60
MAX_HOMO   = 2
REF_MIN    = 2e-4
FORBIDDEN  = {"BsmBI": "CGTCTC", "BsmBI_rc": "GAGACG",
              "PacI": "TTAATTAA", "AsiSI": "GCGATCGC"}
ALLOWED    = {"XhoI": "CTCGAG"}            # Dan: explicitly allowed, do not add back

rc = lambda s: s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
ham = lambda a, b: sum(1 for x, y in zip(a, b) if x != y)
gc = lambda s: (s.count("G") + s.count("C")) / len(s) if s else 0.0


def maxhomo(s):
    best = run = 1 if s else 0
    for i in range(1, len(s)):
        run = run + 1 if s[i] == s[i - 1] else 1
        best = max(best, run)
    return best


def span_run(s, boundary):
    """Longest homopolymer run in s that includes a base on BOTH sides of `boundary`."""
    if not 0 < boundary < len(s) or s[boundary - 1] != s[boundary]:
        return 0
    ch, i, j = s[boundary], boundary - 1, boundary
    while i and s[i - 1] == ch:
        i -= 1
    while j + 1 < len(s) and s[j + 1] == ch:
        j += 1
    return j - i + 1


def has_site(seq, site):
    return site in seq or rc(site) in seq


# --------------------------------------------------------------------------- #
# results
# --------------------------------------------------------------------------- #
class Report(object):
    def __init__(self):
        self.rows = []

    def add(self, ident, who, requirement, ok, detail, info=False):
        self.rows.append((ident, who, requirement, ok, detail, info))

    def render(self):
        w = max(len(r[2]) for r in self.rows)
        fails = 0
        print("\n%-5s %-8s %-*s  %-6s %s" % ("id", "asked by", w, "requirement", "result", "measured"))
        print("-" * (6 + 9 + w + 9 + 40))
        for ident, who, req, ok, detail, info in self.rows:
            mark = "INFO " if info else ("PASS " if ok else "FAIL ")
            if not ok and not info:
                fails += 1
            print("%-5s %-8s %-*s  %-6s %s" % (ident, who, w, req, mark, detail))
        print("-" * (6 + 9 + w + 9 + 40))
        total = sum(1 for r in self.rows if not r[5])
        print("%d of %d required checks passed%s"
              % (total - fails, total, "" if not fails else "   >>> %d FAILED" % fails))
        return fails


# --------------------------------------------------------------------------- #
# readers
# --------------------------------------------------------------------------- #
def load_pool(path):
    """-> list of {name, barcode_rev, barcode_sense, target, oligo, row:dict|None}"""
    # Decide the format from the first line that is not a comment, NOT from a byte
    # window: oligo_library.py's header grows with the input FILENAMES and the flags
    # used, and a realistic invocation already writes 4,467 bytes of it -- so a 4 KB
    # sniff read the header and concluded "this is not our TSV" on the tool's own
    # output. Measured: the vignette's own example squeaked through with 43 bytes to
    # spare and anything with --preset, --scores or --reserve-barcodes did not.
    # A spreadsheet is a ZIP container, and reading it as text gives one "column" named
    # PK\x03\x04...docProps/app.xml -- an error about missing Name and Sequence columns,
    # which is true and useless. The whole point of this script is that it audits pools it
    # did not build, so it is handed vendor workbooks; say what the file is.
    with io.open(path, "rb") as fh:
        if fh.read(4) == b"PK\x03\x04":
            raise SystemExit(
                "%s is a ZIP container -- an .xlsx or .zip, not a text pool. Export the "
                "sheet as CSV with a Name and a Sequence column (or pass this tool's own "
                "TSV); nothing here reads spreadsheets." % path)
    first = ""
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                first = line
                break
    if "\t" in first and "candidate_id" in first:
        with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
            rows = list(csv.DictReader([l for l in fh if not l.startswith("#")],
                                       delimiter="\t"))
        # UPPERCASED HERE, once. A pool written in lower case is the same molecules,
        # but every test below compares against upper-case constants, so it used to be
        # diagnosed as a GC of 0.000 and a geometry that does not match -- a wrong
        # answer with a confident label, on a file that is in fact fine.
        return [{"name": r["candidate_id"], "barcode_rev": r["barcode"].strip().upper(),
                 "barcode_sense": rc(r["barcode"].strip().upper()),
                 "target": r["integrant"].strip().upper(),
                 "oligo": r["reverse_oligo"].strip().upper(), "row": r} for r in rows]
    # vendor order: CSV with Name,Sequence[,...] or FASTA
    oligos = []
    if path.lower().endswith((".fa", ".fasta")):
        name, buf = None, []
        for line in io.open(path, "r", encoding="utf-8", errors="replace"):
            line = line.strip()
            if line.startswith(">"):
                if name:
                    oligos.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
        if name:
            oligos.append((name, "".join(buf)))
        oligos = [(nm, sq.strip().upper()) for nm, sq in oligos]
    else:
        with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
            rdr = csv.DictReader(fh)
            nc = next((c for c in rdr.fieldnames or [] if c.lower() in ("name", "id", "target_id")), None)
            sc = next((c for c in rdr.fieldnames or [] if c.lower() in ("sequence", "seq", "oligo")), None)
            if not (nc and sc):
                raise SystemExit("%s: need Name and Sequence columns; found %s"
                                 % (path, rdr.fieldnames))
            oligos = [(r[nc], r[sc].strip().upper()) for r in rdr]
    out = []
    for name, o in oligos:
        if not (o.startswith(FWD_HANDLE) and o.endswith(REV_HANDLE)):
            raise SystemExit(
                "%s: %s does not have the ABSOLVE-seq geometry "
                "(must start %s and end %s). Refusing to guess where the barcode is."
                % (path, name, FWD_HANDLE, REV_HANDLE))
        mid = o[len(FWD_HANDLE):len(o) - len(REV_HANDLE)]
        if len(mid) <= BC_LEN:
            raise SystemExit("%s: %s is too short to hold a target and a %d nt barcode"
                             % (path, name, BC_LEN))
        bc_rev, rct = mid[-BC_LEN:], mid[:-BC_LEN]
        out.append({"name": name, "barcode_rev": bc_rev, "barcode_sense": rc(bc_rev),
                    "target": rc(rct), "oligo": o, "row": None})
    return out


def load_ref_scores(path):
    """{(chrom, pos0): float} of the REFERENCE alignment's CRISPR-Bulge score."""
    if not path:
        return None
    out = {}
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader((l for l in fh if not l.startswith("##")), delimiter="\t")
        cols = rdr.fieldnames or []
        def pick(*names):
            return next((n for n in names if n in cols), None)
        cc = pick("Chromosome", "chrom", "#Chromosome")
        pc = pick("Start_coordinate_(highest_CRISPR_BULGE)", "Position",
                  "Start_coordinate_(highest_CFD)", "target_start")
        rfc = pick("CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)", "CRISPR-Bulge_ref")
        if not (cc and pc and rfc):
            raise SystemExit("--ref-scores %s: no (chrom, position, CRISPR-Bulge REF) "
                             "columns I recognise; found %s" % (path, cols[:8]))
        for r in rdr:
            try:
                out[(r[cc].strip(), int(r[pc]))] = float(r[rfc])
            except (TypeError, ValueError):
                continue
    return out


def ref_lookup(tbl, chrom, start):
    try:
        p = int(str(start).strip())
    except (TypeError, ValueError):
        return None
    for d in (0, -1, 1):          # extract-flanks is 1-based, integrated is 0-based
        if (chrom, p + d) in tbl:
            return tbl[(chrom, p + d)]
    return None


# --------------------------------------------------------------------------- #
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("panel", metavar="POOL",
                    help="the pool to audit: this tool's own .tsv (every check runs), "
                         "or a vendor order -- Name,Sequence CSV or FASTA -- in the "
                         "assay's geometry, where the checks that need CRISPRme columns "
                         "are skipped rather than passed")
    ap.add_argument("--ref-scores", default=None,
                    help="integrated_results.tsv (or an extract of it) carrying the "
                         "REFERENCE alignment's CRISPR-Bulge score, for check D9")
    ap.add_argument("--reserved", default=None,
                    help="an already-ordered pool whose barcodes must not be reused "
                         "and must stay >= %d away (check X2)" % MIN_HAM)
    args = ap.parse_args(argv)

    P = load_pool(args.panel)
    R = Report()
    n = len(P)
    print("pool: %s   %d member(s)" % (os.path.basename(args.panel), n))
    # AN EMPTY POOL IS NOT A PASSING POOL. Every check below is vacuously true of no
    # members, and min() over no pairs raised an uncaught ValueError anyway -- a
    # traceback reads as a broken tool, not as "you have nothing to order".
    if not P:
        raise SystemExit(
            "%s holds no members. Nothing can be checked, and an empty pool is not a "
            "pool that passed -- if this is our TSV, every row may have been filtered "
            "out; if it is a vendor order, check the Name and Sequence columns."
            % args.panel)

    # ---------------- Dan: the barcode spec ----------------
    lens = sorted({len(p["barcode_rev"]) for p in P})
    R.add("D1", "Dan", "target barcode is 14 nt", lens == [BC_LEN],
          "lengths present: %s" % lens)

    bcs = [p["barcode_rev"] for p in P]
    R.add("D2a", "Dan", "barcodes are distinct", len(set(bcs)) == n,
          "%d distinct of %d" % (len(set(bcs)), n))

    # A name is the only handle the vendor, the plate map and the sequencing readout
    # share. Two molecules under one name is unrecoverable downstream, and it is a thing
    # a real pool has done (219 members under 207 names). The builder refuses it now;
    # a pool from any other tool still has to be checked.
    nms = [p["name"] for p in P]
    dup = sorted(k for k, c in Counter(nms).items() if c > 1)
    R.add("D2c", "Dan", "names are distinct (the vendor's only handle on a molecule)",
          not dup, "%d distinct of %d%s"
          % (len(set(nms)), n, "  e.g. " + str(dup[:3]) if dup else ""))

    d = Counter(ham(a, b) for a, b in itertools.combinations(bcs, 2))
    mn = min(d) if d else BC_LEN
    R.add("D2b", "Dan", "pairwise Hamming >= %d" % MIN_HAM, mn >= MIN_HAM,
          "min %d, max %d over %s pairs" % (mn, max(d) if d else 0, format(sum(d.values()), ",")))

    g = [gc(b) for b in bcs]
    bad = [p["name"] for p, x in zip(P, g) if not GC_LO - 1e-9 <= x <= GC_HI + 1e-9]
    R.add("D3", "Dan", "barcode GC in [%.2f, %.2f]" % (GC_LO, GC_HI), not bad,
          "%.3f-%.3f, %d outside%s" % (min(g), max(g), len(bad),
                                       "  e.g. " + bad[0] if bad else ""))

    bad = [p["name"] for p in P if maxhomo(p["barcode_rev"]) > MAX_HOMO]
    R.add("D4", "Dan", "homopolymer <= %d inside the barcode" % MAX_HOMO, not bad,
          "max run %d, %d violation(s)" % (max(maxhomo(b) for b in bcs), len(bad)))

    # AN AMBIGUITY CODE IS A MIXTURE, NOT A MOLECULE. An N in an oligo is 4 molecules
    # ordered under one name and one barcode; the builder refuses one, and an auditor
    # that passes a pool holding one is worse than no auditor. (A pool written in lower
    # case is fine -- load_pool uppercases.)
    nonacgt = sorted({(p["name"], ch) for p in P for ch in set(p["oligo"])
                      if ch not in "ACGT"})
    R.add("D7", "Dan", "every ordered base is A, C, G or T", not nonacgt,
          "%d oligo(s) carry an ambiguity code%s"
          % (len({x[0] for x in nonacgt}),
             "  e.g. " + str(nonacgt[:3]) if nonacgt else ""))

    # TWO MOLECULES WITH ONE SEQUENCE CANNOT BE TOLD APART, because the read IS the
    # sequence. The builder collapses them into one member; a pool from another tool may
    # not, and the two would then split the reads of one molecule between two names.
    integ = Counter(p["target"] for p in P)
    dupi = sorted(k for k, c in integ.items() if c > 1)
    R.add("D2d", "Dan", "integrants are distinct (the read IS the sequence)", not dupi,
          "%d distinct of %d%s" % (len(integ), n,
                                   "  e.g. " + str(dupi[:2]) if dupi else ""))

    # ---------------- Dan: restriction sites, both strands ----------------
    for nm, site in sorted(FORBIDDEN.items()):
        in_bc = [p["name"] for p in P if has_site(p["barcode_rev"], site)]
        R.add("D5-%s" % nm, "Dan", "no %s (%s) in a barcode, either strand" % (nm, site),
              not in_bc, "%d barcode(s)%s" % (len(in_bc), "  " + str(in_bc[:3]) if in_bc else ""))
    # WHERE a site sits decides whether it can be designed around, and ONLY a hit that
    # touches the BARCODE is the barcode's to fix. One wholly inside the integrant is the
    # target's own genomic DNA; one that straddles the integrant and a CONSTANT handle is
    # equally beyond reach -- the barcode sits 20+ nt away and no draw moves it. Calling
    # either of those "fixable by choosing another barcode" hard-fails an order against an
    # instruction nothing can satisfy, and it is the rule oligo_library.py and METHODS.md
    # already state: reported, not refused. (DEFAULT_REVERSE_HEAD ends ...GATCT, so an
    # integrant ending TTAATTA completes PacI across that boundary -- a real pool.)
    #
    # One frame, scanned once. The sense cassette CONSTANT+tBC+target is the reverse
    # complement of the ordered oligo minus its 5' handle, so scanning both counted every
    # site twice; both strands are covered here by searching the site AND its reverse
    # complement, and FORBIDDEN entries that are each other's reverse complement (BsmBI /
    # BsmBI_rc) are one physical site, not two.
    enzymes, seen_site = [], set()
    for nm, site in sorted(FORBIDDEN.items()):
        if site in seen_site:
            continue
        seen_site.update((site, rc(site)))
        enzymes.append((nm, site))
    genomic, junction, inbc, immovable = [], [], [], []
    for p in P:
        tlo = len(FWD_HANDLE)
        blo = tlo + len(p["target"])
        regions = [("5handle", 0, tlo), ("target", tlo, blo),
                   ("barcode", blo, blo + BC_LEN),
                   ("3handle", blo + BC_LEN, len(p["oligo"]))]
        for nm, site in enzymes:
            for pat in sorted({site, rc(site)}):
                i = p["oligo"].find(pat)
                while i >= 0:
                    touched = sorted({lbl for lbl, a, b in regions
                                      if i < b and i + len(pat) > a})
                    rec = (p["name"], nm, pat)
                    if touched == ["barcode"]:
                        inbc.append(rec)
                    elif "barcode" in touched:
                        junction.append(rec + ("+".join(touched),))
                    elif touched == ["target"]:
                        genomic.append(rec)
                    else:
                        immovable.append(rec + ("+".join(touched),))
                    i = p["oligo"].find(pat, i + 1)
    beyond = genomic + [r[:3] for r in immovable]
    R.add("D5-dna", "Dan", "forbidden site NO barcode can remove (genomic, or across a "
          "constant handle)", True, "%d -- not designable around, decide by hand%s"
          % (len(beyond), "  " + str((genomic + immovable)[:2]) if beyond else ""),
          info=True)
    R.add("D5-junc", "Dan/Jiecong",
          "forbidden site created AT a junction by the barcode", not junction,
          "%d%s -- fixable by choosing another barcode"
          % (len(junction), "  " + str(junction[:2]) if junction else ""))
    R.add("D5-bc", "Dan", "forbidden site wholly inside a barcode", not inbc,
          "%d%s" % (len(inbc), "  " + str(inbc[:2]) if inbc else ""))

    xh = [p["name"] for p in P if has_site(p["barcode_rev"], ALLOWED["XhoI"])]
    R.add("D6", "Dan", "XhoI is ALLOWED (must not be filtered)", True,
          "%d barcode(s) contain CTCGAG -- permitted%s"
          % (len(xh), "  " + str(xh[:2]) if xh else ""), info=True)

    # ---------------- Jiecong: geometry ----------------
    bad = [p["name"] for p in P
           if p["oligo"] != FWD_HANDLE + rc(p["target"]) + p["barcode_rev"] + REV_HANDLE]
    R.add("J1", "Jiecong", "oligo == handle + rc(target) + tBC + handle", not bad,
          "%d/%d exact%s" % (n - len(bad), n, "  e.g. " + bad[0] if bad else ""))

    ol = [len(p["oligo"]) for p in P]
    # NAME THE OFFENDERS. A range is not actionable: a pool may ship a known over-length
    # oligo deliberately (a prime-editing window plus an insertion at the site reaches
    # 101 nt) and the lab then has to tell its vendor WHICH one, not that the maximum
    # was 101.
    over = sorted(((len(p["oligo"]), p["name"]) for p in P if len(p["oligo"]) >= 100),
                  reverse=True)
    R.add("J2", "Jiecong", "oligo length < 100 nt", not over,
          "%d-%d nt%s" % (min(ol), max(ol),
                          "; %d at or over 100: %s" % (
                              len(over),
                              ", ".join("%s (%d nt)" % (nm, L) for L, nm in over[:4]))
                          if over else ""))

    spans = [UMI_LEN + len(CONSTANT) + BC_LEN + len(p["target"]) for p in P]
    R.add("J3", "Jiecong", "R1 insert span fits PE150", max(spans) <= 150,
          "%d-%d nt (pBC %d + constant %d + tBC %d + target)"
          % (min(spans), max(spans), UMI_LEN, len(CONSTANT), BC_LEN))

    bad = [p["name"] for p in P if rc(p["barcode_sense"]) != p["barcode_rev"]]
    R.add("J4", "Jiecong", "both tBC orientations are consistent", not bad,
          "%d/%d" % (n - len(bad), n))

    # the junction constraint Jiecong enforces and we did not
    viol = defaultdict(list)
    for p in P:
        s = CONSTANT + p["barcode_sense"] + p["target"]
        for lbl, b in (("Constant|tBC", len(CONSTANT)),
                       ("tBC|Target", len(CONSTANT) + BC_LEN)):
            r = span_run(s, b)
            if r > MAX_HOMO:
                viol[lbl].append((p["name"], r))
    tot = sum(len(v) for v in viol.values())
    R.add("J5", "Jiecong", "homopolymer <= %d ACROSS both junctions" % MAX_HOMO, tot == 0,
          "%d violation(s): %s" % (tot, {k: Counter(r for _, r in v) for k, v in viol.items()}
                                   if tot else "none"))

    # Jiecong's check: zero hits across the whole ordered oligo, both strands -- excluding
    # what no barcode can remove (the target's own DNA, or a site against a constant
    # handle). Those are D5-dna's to report; failing J6 on them asks for a redraw that
    # cannot help.
    designed = len(junction) + len(inbc)
    R.add("J6", "Jiecong",
          "0 forbidden sites across the ordered oligo that the DESIGN created",
          designed == 0, "%d (%d junction, %d in-barcode); %d hit(s) excluded as "
          "beyond any barcode's reach" % (designed, len(junction), len(inbc), len(beyond)))

    # the handles must be exactly the published ones, nothing extra
    R.add("J7", "Jiecong/Dan", "no BsmBI site or GG overhang added by us",
          not has_site(FWD_HANDLE, FORBIDDEN["BsmBI"])
          and not has_site(REV_HANDLE, FORBIDDEN["BsmBI"]),
          "handles are the published 21/23 nt; sites come from the outer PCR primers")

    # ---------------- Dan/Tim: the biology ----------------
    rows = [p["row"] for p in P if p["row"]]
    if rows:
        unaligned = [r for r in rows if r.get("target_found") == "unaligned"]
        bad = [r["candidate_id"] for r in unaligned
               if r.get("crispr_bulge") not in ("NA", "", "-", None)]
        R.add("D8", "Dan", "unaligned targets carried verbatim, no invented score",
              not bad, "%d unaligned, %d with a score" % (len(unaligned), len(bad)))

        ctrl = [r for r in rows if r.get("is_control", "-") not in ("-", "", None)]
        R.add("D10", "Dan", "the on-target is in the pool as a control", bool(ctrl),
              "%d control row(s): %s" % (len(ctrl), [r["candidate_id"] for r in ctrl][:3]))

        tf = Counter(r.get("target_found") for r in rows)
        R.add("T1", "Tim", "every member states whether it bears the protospacer",
              all(r.get("target_found") for r in rows), str(dict(tf)), info=True)

        L = Counter(int(r["integrant_length"]) for r in rows)
        R.add("T2", "Tim", "mixed integrant lengths are kept, not silently dropped",
              True, "lengths %s -- indels and bulges move the span" % dict(sorted(L.items())),
              info=True)

        if args.ref_scores:
            tbl = load_ref_scores(args.ref_scores)
            refs = [r for r in rows
                    if r.get("allele") == "reference"
                    and r.get("target_found") != "unaligned"
                    and r.get("is_control", "-") in ("-", "", None)]
            below, unjoined = [], []
            for r in refs:
                sc = ref_lookup(tbl, r.get("chrom", ""), r.get("target_start", ""))
                if sc is None:
                    unjoined.append(r["candidate_id"])
                elif sc <= REF_MIN:
                    below.append((r["candidate_id"], sc))
            R.add("D9", "Dan",
                  "a reference member only where CB_ref > %g" % REF_MIN,
                  not below and not unjoined,
                  "%d reference member(s): %d below threshold, %d unjoined%s"
                  % (len(refs), len(below), len(unjoined),
                     "  e.g. " + str(below[0]) if below else ""))
        else:
            R.add("D9", "Dan", "a reference member only where CB_ref > %g" % REF_MIN,
                  True, "NOT CHECKED -- pass --ref-scores to check this", info=True)
    else:
        R.add("INFO", "-", "pool has no CRISPRme columns (vendor order)", True,
              "checks D8/D9/D10/T1/T2 need our TSV", info=True)

    # ---------------- extending an ordered pool ----------------
    if args.reserved:
        Q = load_pool(args.reserved)
        # EXTENDING an ordered pool, not competing with it. A returning molecule SHOULD
        # carry the barcode it was ordered under -- that is the point. What must not
        # happen is a reserved barcode landing on a DIFFERENT molecule, or a genuinely
        # new barcode sitting too close to a reserved one.
        # WHAT COUNTS AS "THE SAME MOLECULE" MUST MATCH THE BUILDER'S ANSWER. It used to
        # be the integrant alone -- a sequence -- and a sequence is exactly what a re-cut
        # changes: widen the window for a prime-editing RTT arm and every aligned
        # integrant grows. The builder carries a barcode across that on site + variant
        # set, so against a correctly re-cut pool this read 225 of 236 reserved barcodes
        # as MISUSED while the builder's own transcript said 234 had been carried over on
        # purpose -- the two tools calling the same pool right and wrong, with the red one
        # telling the lab to re-barcode and orphan its first run's reads.
        #
        # So: the sequence first, the site second, the same order and the same key the
        # builder uses. The site key needs coordinates, so it exists only where BOTH
        # pools are this tool's TSV; a vendor order carries none and none is invented.
        def _site(p):
            r = p.get("row") or {}
            if not r.get("chrom") or r.get("target_found") == "unaligned":
                return None
            v = ",".join(sorted(x.strip() for x in (r.get("variants") or "").split(",")
                                if x.strip() and x.strip() != "-"))
            return (r["chrom"], r.get("target_start", ""), r.get("target_strand", ""), v)

        byseq = {p["target"]: p["barcode_rev"] for p in Q}
        bysite = {k: p["barcode_rev"] for p in Q for k in (_site(p),) if k}

        def reserved_bc(p):
            """The barcode this member was ordered under, by either key, or None."""
            if p["target"] in byseq:
                return byseq[p["target"]]
            k = _site(p)
            return bysite.get(k) if k else None

        bybc = {p["barcode_rev"]: p for p in Q}
        misused = [p["name"] for p in P
                   if p["barcode_rev"] in bybc
                   and reserved_bc(p) != p["barcode_rev"]]
        R.add("X2a", "ours", "no reserved barcode landed on a different molecule",
              not misused, "%d of %d reserved barcode(s) misused%s"
              % (len(misused), len(bybc), "  " + str(misused[:3]) if misused else ""))
        fresh = [p for p in P if reserved_bc(p) is None]
        cross = min((ham(p["barcode_rev"], b) for p in fresh for b in bybc),
                    default=BC_LEN)
        R.add("X2b", "ours",
              "new barcodes stay >= %d from every reserved one" % MIN_HAM,
              cross >= MIN_HAM,
              "%d new member(s); closest to a reserved barcode is %d" % (len(fresh), cross))
        both = [p["name"] for p in P if reserved_bc(p) is not None]
        same = [p["name"] for p in P if reserved_bc(p) == p["barcode_rev"]]
        byseq_n = sum(1 for p in P if p["target"] in byseq)
        # NOT VACUOUS. `len(same) == len(both)` is also true of 0 == 0, so a ledger that
        # matched NOTHING passed this check -- which is the failure --reserve-barcodes
        # exists to prevent, scoring a PASS. A reserved pool was supplied; if not one
        # molecule in it is here, say so.
        R.add("X2c", "ours", "returning molecules keep their ordered barcode",
              bool(both) and len(same) == len(both),
              "%d molecule(s) in both pools (%d by sequence, %d by site), %d keep the "
              "ordered barcode%s"
              % (len(both), byseq_n, len(both) - byseq_n, len(same),
                 "  -- NONE of the %d reserved molecule(s) is in this pool: either it is "
                 "a different panel, or you reserved from a vendor order across a re-cut, "
                 "which carries no coordinates and so cannot match by site" % len(Q)
                 if not both else ""))
        allbc = bcs + [b for b in bybc if b not in set(bcs)]
        comb = min((ham(a, b) for a, b in itertools.combinations(allbc, 2)),
                   default=BC_LEN)
        R.add("X2d", "ours",
              "the COMBINED pool still resolves (>= %d everywhere)" % MIN_HAM,
              comb >= MIN_HAM,
              "%d distinct barcodes once merged; closest pair %d" % (len(allbc), comb))

    fails = R.render()
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
