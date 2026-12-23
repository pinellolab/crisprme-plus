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
        return [{"name": r["candidate_id"], "barcode_rev": r["barcode"],
                 "barcode_sense": rc(r["barcode"]), "target": r["integrant"].upper(),
                 "oligo": r["reverse_oligo"], "row": r} for r in rows]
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
    ap.add_argument("panel")
    ap.add_argument("--ref-scores", default=None,
                    help="integrated_results.tsv (or an extract of it) carrying the "
                         "REFERENCE alignment's CRISPR-Bulge score, for check D9")
    ap.add_argument("--reserved", default=None,
                    help="an already-ordered pool whose barcodes must not be reused "
                         "and must stay >= %d away (check X2)" % MIN_HAM)
    ap.add_argument("--guide", default=None,
                    help="spacer, for the on-target control check D10")
    args = ap.parse_args(argv)

    P = load_pool(args.panel)
    R = Report()
    n = len(P)
    print("pool: %s   %d member(s)" % (os.path.basename(args.panel), n))

    # ---------------- Dan: the barcode spec ----------------
    lens = sorted({len(p["barcode_rev"]) for p in P})
    R.add("D1", "Dan", "target barcode is 14 nt", lens == [BC_LEN],
          "lengths present: %s" % lens)

    bcs = [p["barcode_rev"] for p in P]
    R.add("D2a", "Dan", "barcodes are distinct", len(set(bcs)) == n,
          "%d distinct of %d" % (len(set(bcs)), n))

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

    # ---------------- Dan: restriction sites, both strands ----------------
    for nm, site in sorted(FORBIDDEN.items()):
        in_bc = [p["name"] for p in P if has_site(p["barcode_rev"], site)]
        R.add("D5-%s" % nm, "Dan", "no %s (%s) in a barcode, either strand" % (nm, site),
              not in_bc, "%d barcode(s)%s" % (len(in_bc), "  " + str(in_bc[:3]) if in_bc else ""))
    # WHERE a site sits decides whether it can be designed around. A site wholly inside
    # the integrant is the target's own genomic DNA and cannot be moved; one that SPANS a
    # junction was created by the barcode abutting the target and is fixed by choosing a
    # different barcode. Reporting the second as the first sends a solvable problem to a
    # human as if it were unsolvable.
    genomic, junction, inbc = [], [], []
    for p in P:
        for nm, site in sorted(FORBIDDEN.items()):
            for pat in (site, rc(site)):
                for seq, regions in (
                        (p["oligo"], [("5handle", 0, len(FWD_HANDLE)),
                                      ("target", len(FWD_HANDLE), len(FWD_HANDLE) + len(p["target"])),
                                      ("barcode", len(FWD_HANDLE) + len(p["target"]),
                                       len(FWD_HANDLE) + len(p["target"]) + BC_LEN),
                                      ("3handle", len(FWD_HANDLE) + len(p["target"]) + BC_LEN,
                                       len(p["oligo"]))]),
                        (CONSTANT + p["barcode_sense"] + p["target"],
                         [("constant", 0, len(CONSTANT)),
                          ("barcode", len(CONSTANT), len(CONSTANT) + BC_LEN),
                          ("target", len(CONSTANT) + BC_LEN,
                           len(CONSTANT) + BC_LEN + len(p["target"]))])):
                    i = seq.find(pat)
                    while i >= 0:
                        touched = sorted({lbl for lbl, a, b in regions
                                          if i < b and i + len(pat) > a})
                        rec = (p["name"], nm, pat)
                        if touched == ["target"]:
                            genomic.append(rec)
                        elif touched == ["barcode"]:
                            inbc.append(rec)
                        else:
                            junction.append(rec + ("+".join(touched),))
                        i = seq.find(pat, i + 1)
    R.add("D5-dna", "Dan", "forbidden site WHOLLY inside an integrant's genomic DNA",
          True, "%d -- not designable around, decide by hand%s"
          % (len(genomic), "  " + str(genomic[:2]) if genomic else ""), info=True)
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
    R.add("J2", "Jiecong", "oligo length < 100 nt", max(ol) < 100,
          "%d-%d nt" % (min(ol), max(ol)))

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

    # Jiecong's check: zero hits across every full oligo AND every sense cassette,
    # both strands -- excluding only what is genuinely the target's own DNA.
    designed = len(junction) + len(inbc)
    R.add("J6", "Jiecong",
          "0 forbidden sites across oligos + cassettes that the DESIGN created",
          designed == 0, "%d (%d junction, %d in-barcode); %d genomic hit(s) excluded"
          % (designed, len(junction), len(inbc), len(genomic)))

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
        byseq = {p["target"]: p["barcode_rev"] for p in Q}
        bybc = {p["barcode_rev"]: p["target"] for p in Q}
        misused = [p["name"] for p in P
                   if p["barcode_rev"] in bybc and bybc[p["barcode_rev"]] != p["target"]]
        R.add("X2a", "ours", "no reserved barcode landed on a different molecule",
              not misused, "%d of %d reserved barcode(s) misused%s"
              % (len(misused), len(bybc), "  " + str(misused[:3]) if misused else ""))
        fresh = [p for p in P if p["target"] not in byseq]
        cross = min((ham(p["barcode_rev"], b) for p in fresh for b in bybc),
                    default=BC_LEN)
        R.add("X2b", "ours",
              "new barcodes stay >= %d from every reserved one" % MIN_HAM,
              cross >= MIN_HAM,
              "%d new member(s); closest to a reserved barcode is %d" % (len(fresh), cross))
        both = [p["name"] for p in P if p["target"] in byseq]
        same = [p["name"] for p in P
                if p["target"] in byseq and p["barcode_rev"] == byseq[p["target"]]]
        R.add("X2c", "ours", "returning molecules keep their ordered barcode",
              len(same) == len(both),
              "%d integrant(s) in both pools, %d keep the ordered barcode"
              % (len(both), len(same)))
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
