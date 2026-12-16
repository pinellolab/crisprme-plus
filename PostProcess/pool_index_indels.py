#!/usr/bin/env python

import os
import shlex
import shutil
import sys
import tempfile
from multiprocessing import Pool
from datetime import datetime

# THE EXECUTABLE BODY IS BEHIND __main__, AND THE WORKERS ARE SEEDED EXPLICITLY.
#
# This module read sys.argv and opened a multiprocessing Pool AT IMPORT TIME. On
# macOS and Windows multiprocessing starts children with SPAWN, which re-executes
# the parent module in every child (multiprocessing/spawn.py _fixup_main_from_path)
# -- so the child re-ran the Pool line and spawned again, without bound. Measured on
# 2026-11-22: two single stderr files of 86 GB each, 172 GB from two test runs, part
# of 289 GB that filled the machine to zero bytes free and stopped the release work.
#
# Linux uses FORK, where a child never re-imports the module, so this was invisible
# on CI, on ml00*, in Docker and in all nineteen release gates. It needs a macOS or
# Windows source install to appear at all.
#
# The guard alone would stop the recursion but leave the children useless: under
# spawn they import this module fresh, so the configuration below -- which the
# worker reads as globals -- would be absent (or, read from the child's own argv,
# wrong). _init_worker seeds it instead. Under fork that is a no-op: the child
# already inherited the identical values, and it re-assigns the same ones.


def _read_config(argv):
    """The parent's configuration, from its command line. One place, so the child
    receives exactly what the parent computed rather than re-deriving it.
    """
    indels_folder = argv[1]
    pam_file = argv[2]
    true_pam = argv[3]
    ref_name = argv[4]
    vcf_name = argv[5]
    bMax = argv[6]
    ncpus = argv[7]
    variant_index = (argv[8] if len(argv) > 8
                     else f"{true_pam}_{bMax}_{ref_name}+{vcf_name}")
    return {
        "indels_folder": indels_folder,
        "pam_file": pam_file,
        "true_pam": true_pam,
        "ref_name": ref_name,
        "vcf_name": vcf_name,
        "bMax": bMax,
        "ncpus": ncpus,
        "variant_index": variant_index,
        "LOG_DIR": os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(indels_folder))),
            "Dictionaries", f"log_indels_{vcf_name}"),
    }


def _init_worker(cfg):
    """Seed a worker with the parent's configuration.

    Under FORK this is inert -- the child inherited these exact values already and
    simply rebinds them to themselves. Under SPAWN it is what makes the child usable
    at all, since it imported this module without ever seeing the parent's argv.
    """
    globals().update(cfg)


# Declared so the module imports cleanly in a spawn child before _init_worker runs,
# and so a reader sees what the worker depends on. The parent overwrites them from
# its own argv; a child receives them through the initializer.
indels_folder = None
pam_file = None
true_pam = None
ref_name = None
vcf_name = None
bMax = None
ncpus = None
variant_index = None
LOG_DIR = None
# A CONSTANT, not configuration. Sweeping it into _read_config left a None
# placeholder here, and test_indel_empty_chromosome asserts both pool scripts declare
# this record name identically at module level -- a cross-script guard that caught it.
NO_TARGETS = ".no_targets"
# computed by main(); the workers need them, so they are declared and seeded too
build_pam = None
build_pam_arg = None

# THE AUTHORITATIVE SET: every module global index_indels and its callees read. A spawn
# child imports this module without the parent's argv, so anything missing here is a
# NameError in the worker. test_pool_spawn_safety recomputes it from the AST and fails
# if the code drifts from this list.
WORKER_GLOBALS = ("LOG_DIR", "NO_TARGETS", "bMax", "build_pam", "build_pam_arg",
                  "indels_folder", "ref_name", "true_pam", "vcf_name")


def _fake_genome_is_empty(fake_dir):
    """True when every FASTA in this chromosome's fake-indel genome is header-only.

    The enricher writes one fake contig per chromosome from the windows of the
    indels some sample carries, so a chromosome with none gets a FASTA with no
    sequence. There is nothing to index: buildTST writes no .bin for it (before
    CRISPRitz 2.9.1 it segfaulted, which the exit-status check 2.9.1 adds would
    report as a failed build). The search skips the same
    chromosome on its indel log (pool_search_indels._logged_no_indels). No FASTA at
    all is not "empty": it is left to fail as before.
    """
    try:
        fastas = [f for f in os.listdir(fake_dir) if f.endswith((".fa", ".fasta"))]
    except OSError:
        return False
    if not fastas:
        return False
    for f in fastas:
        with open(os.path.join(fake_dir, f)) as fh:
            for line in fh:
                if line.strip() and not line.startswith(">"):
                    return False
    return True


def _pam_line(pam_file):
    """The sequence and the number of a PAM file, as crispritz.py reads them."""
    with open(pam_file) as fh:
        seq, size = fh.read().split()[:2]
    return seq, int(size)


def _index_pam(pam_file):
    """The PAM index-genome names an index by, read from ``pam_file`` as crispritz.py
    reads it: the first |n| bases of its sequence for a 5' PAM (n < 0), the last n
    for a 3' one."""
    seq, size = _pam_line(pam_file)
    return seq[:-size] if size < 0 else seq[-size:]


def _own_pam():
    """``(line, name)`` when the PAM of ``pam_file`` is not ``true_pam``, the PAM of the
    variant index this INDELS index goes with: the PAM line (``"<sequence> <n>"``) of the
    PAM file that index was built with, and that file's name (None where the index does
    not record it). Else None.

    That variant index is then a PAM-less one standing in for the search's PAM (NNN_3
    serving NRG, or NNNNNNNN_3 under --prune-pam, as complete-search resolves one), or
    under --prune-pam a dedicated one of a PAM that holds it (NRR_3 serving NGG), and
    the search builds its INDELS index, when it is missing, with the PAM file of the
    search. index-genome names an index by the PAM of its PAM file, so that build went
    into <search PAM>_<N>_<ref>+<vcf>_INDELS, where the search does not look: finding no
    sub-index in <true_pam>_<N>_<ref>+<vcf>_INDELS, it searched each chromosome's fake-indel
    genome without bulges, and lost the bulged indel off-targets with no error.
    build-index-only records the PAM file of a build in the variant index's .pam_build
    (``<name> <length> <n>``); without that record, the line is the search PAM file's
    guide around ``true_pam``."""
    try:
        seq, size = _pam_line(pam_file)
    except (OSError, ValueError):
        return None  # (index-genome says what is wrong with it)
    if (seq[:-size] if size < 0 else seq[-size:]) == true_pam:
        return None
    k = len(true_pam)
    guide, n, name = len(seq) - abs(size), (k if size > 0 else -k), None
    try:
        with open(os.path.join("genome_library", variant_index, ".pam_build")) as fh:
            built = fh.read().rsplit(None, 2)
        if len(built) == 3 and abs(int(built[2])) == k and int(built[1]) > k:
            name, guide, n = built[0], int(built[1]) - k, int(built[2])
    except (OSError, ValueError):
        pass
    return ("N" * guide + true_pam if n > 0 else true_pam + "N" * guide) + f" {n}", name


def _sub_index(chrom):
    """Where index-genome writes ``chrom``'s sub-index: its outer directory takes the PAM
    of the PAM file, the sub-index the name given."""
    return os.path.join(
        "genome_library",
        f"{_index_pam(build_pam)}_{bMax}_{ref_name}+{vcf_name}_INDELS",
        f"{true_pam}_{bMax}_fake{chrom}",
    )


def _record_no_targets(chrom, fake_dir):
    """After index-genome has built ``chrom``'s sub-index: when it holds no .bin and
    no contig of the fake-indel genome holds a target, by buildTST's own rule (the
    crispritz_bins check build-index-only makes, by the rule of the index format the
    installed CRISPRitz writes, the one that has just built it), write NO_TARGETS into
    it. Nothing is written for a sub-index with a .bin, nor for one whose genome holds a
    target (the engine left out its .bin, as with the disk's inode table full:
    build-index-only fails on it) or is read otherwise than buildTST reads it: a search
    refuses such a sub-index. Returns the status of this step: 1 when the record could
    not be written."""
    try:
        import crispritz_bins
        import index_fit

        sub = _sub_index(chrom)
        if any(f.endswith(".bin") for f in os.listdir(sub)):
            return 0
        # (index-genome indexes each .fa there, and none is not "no target")
        if not any(f.strip().split(".")[-1] == "fa" for f in os.listdir(fake_dir)):
            return 0
        missing, unread = crispritz_bins.missing_bins(sub, fake_dir, build_pam, int(bMax),
                                                      index_fit.engine_index_format())
    except (ImportError, OSError, ValueError, IndexError):
        return 0
    if missing or unread:
        return 0
    record = os.path.join(sub, NO_TARGETS)
    try:
        with open(record, "w") as fh:
            fh.write(
                f"built, 0 targets: no window of {os.path.basename(os.path.normpath(fake_dir))} "
                f"holds a target of {os.path.basename(build_pam)} with -bMax {bMax}, so "
                f"buildTST wrote no .bin\n"
            )
    except OSError as exc:
        print(f"Indexing INDELs in {chrom}: could not write {record} ({exc})", flush=True)
        return 1
    print(f"No {true_pam} target in the indels of {chrom}: its index holds no .bin "
          f"({record} records it)", flush=True)
    return 0


def _contigs_left_out():
    """The contigs with indels that get no sub-index: those with an underscore in their
    name. The chromosome the loop below takes from such a directory is what follows its
    last underscore, a fake-indel genome that is not there: index-genome says so, on the
    stdout it sends away, and exits 0, on every release. build-index-only expects no
    sub-index of them, and a search with bulges requires none. A header-only genome
    (no indels) is not left out of anything."""
    prefix = f"fake_{vcf_name}_"
    contigs = []
    for f in sorted(os.listdir(indels_folder)):
        if f.startswith(prefix) and "_" in f[len(prefix):]:
            try:
                if _fake_genome_is_empty(os.path.join(indels_folder, f)):
                    continue
            except (OSError, UnicodeDecodeError):
                pass
            contigs.append(f[len(prefix):])
    return contigs


def _window_disagreement(chrom, fake_dir):
    """The ERROR for ``chrom`` when its fake-indel genome holds other windows than its indel
    log records (indel_window.fake_window_disagreement): the two come from two enrichments
    (a download installs an index's logs, not the enrichment they come from, beside one made
    here by another CRISPRitz), and the sub-index, which records the log's windows
    (_record_index), would be read with that log, every indel row of it misplaced. None
    where they agree, or nothing tells."""
    import indel_window

    how = indel_window.fake_window_disagreement(os.path.join(fake_dir, f"fake{chrom}.fa"),
                                                indel_window.log_path(LOG_DIR, chrom))
    if not how:
        return None
    return (f"ERROR: the fake-indel genome of {chrom} ({os.path.normpath(fake_dir)}) and its "
            f"indel log, in "
            f"{LOG_DIR}, come from two enrichments: {how}. An INDELS index built from it would "
            f"be read with that log, every indel off-target of {chrom} misplaced. Install the "
            f"dataset's enrichment and its dictionaries from one build or one download "
            f"(build-index-only, run on the dataset, says what to remove)")


def index_indels(chrom):
    fake_dir = f"{indels_folder}/fake_{vcf_name}_{chrom}"
    if _fake_genome_is_empty(fake_dir):
        print(f"No indels on {chrom}: nothing to index", flush=True)
        return
    said = _window_disagreement(chrom, fake_dir)
    if said:  # (stderr: the search fails this step on it, as on an engine error)
        sys.stderr.write(said + "\n")
        sys.stderr.flush()
        return 1
    # (flushed, as every line of a worker: the pool's exit terminates the workers, and
    # what one still holds in its buffer is lost)
    print("Indexing INDELs in", chrom, flush=True)
    status = os.system(
        f"crispritz.py index-genome {ref_name}+{vcf_name}_INDELS/{true_pam}_{bMax}_fake{chrom} {indels_folder}/fake_{vcf_name}_{chrom} {build_pam_arg} -bMax {bMax} -th 1  >/dev/null"
    )  # {indels_folder}/fake_{vcf_name}_{chrom}
    if not status:
        status = _record_no_targets(chrom, fake_dir)
    if not status:
        _record_index(chrom)
    print("Indexing ended for INDELs in", chrom, flush=True)
    return status


def _log_window(chrom):
    """The fake-indel windows (left, right) of ``chrom``'s indel log, which records each
    window's start and end (indel_window): the windows its fake-indel genome holds, which
    the sub-index records. None where the log is not there, holds no row, or holds two
    widths (it is then no log of this genome)."""
    import indel_window

    path = indel_window.log_path(LOG_DIR, chrom)
    try:
        found = indel_window.log_windows(path) if path else set()
    except (OSError, ValueError, EOFError):
        return None
    return next(iter(found)) if len(found) == 1 else None


def _record_index(chrom):
    """Record in ``chrom``'s sub-index, which index-genome has just built, what it holds
    (index_fit.write_index_meta): its index format among it, which a sub-index with no .bin
    records nowhere else, and the fake-indel windows it was built from, which its indel log
    tells (_log_window): a search refuses the sub-index beside a log of other windows. A
    record that cannot be written is said on stdout."""
    sub = _sub_index(chrom)
    if not os.path.isdir(sub):
        return
    try:
        import index_fit

        why = index_fit.write_index_meta(sub, build_pam, built=True,
                                         indel_window=_log_window(chrom))
    except (ImportError, OSError) as exc:
        why = str(exc)
    if why:
        print(f"Indexing INDELs in {chrom}: {why}", flush=True)


def main():
    """The parent's work. Behind __main__ so a spawn child never re-runs it."""
    globals().update(_read_config(sys.argv))
    chrs = []
    for f in os.listdir(indels_folder):
        if "chr" in f:
            chrs.append(f.split("_")[-1])

    left_out = _contigs_left_out()
    if left_out:
        print(f"No INDELS sub-index for {', '.join(left_out)}: a contig with an underscore in its "
              f"name gets none, so a search does not find the indel off-targets there that need a "
              f"bulge", flush=True)

    # The PAM file index-genome builds with: the one given, but for a PAM-less variant
    # index that stands in for its PAM, a file of the PAM that index was built with
    # (_own_pam), so that this INDELS index is the one build-index-only builds with it,
    # where the search looks for it.
    build_pam = build_pam_arg = pam_file
    own = _own_pam()
    own_dir = None
    if own:
        try:
            own_dir = tempfile.mkdtemp(prefix="crisprme_indels_pam_")
            build_pam = os.path.join(own_dir, f"{true_pam}.txt")
            with open(build_pam, "w") as fh:
                fh.write(own[0] + "\n")
        except OSError as exc:
            # (stderr: the search fails this step on it, as on an engine error)
            sys.stderr.write(f"ERROR: could not write the PAM file of {true_pam} to index the "
                             f"INDELs with ({exc})\n")
            if own_dir:
                shutil.rmtree(own_dir, ignore_errors=True)
            sys.exit(1)
        build_pam_arg = shlex.quote(build_pam)
        # (a PAM-less one, or a dedicated one of a PAM that holds the search's: NRR for NGG)
        _what = "PAM-less" if set(true_pam) == {"N"} else f"of the PAM {true_pam}"
        print(f"The variant index {os.path.basename(variant_index)} is {_what} and stands in "
              f"for {_index_pam(pam_file)}: indexing the INDELs with its own PAM ({own[0]}"
              + (f", as {own[1]}" if own[1] else "") + ")", flush=True)

    try:
        # The workers are SEEDED, not left to re-derive the configuration. Under fork
        # the initializer rebinds values the child already inherited -- inert. Under
        # spawn it is the only way the child learns them, since it imported this module
        # without ever seeing the parent's argv.
        # EVERY global index_indels and its callees read, derived from the CALL
        # GRAPH rather than from memory. Seeding build_pam_arg but not build_pam left
        # the workers raising NameError -- caught by the index-build benchmark in CI,
        # which is the one gate that actually runs this path.
        # LOCALS OVER GLOBALS. Wrapping the body in main() made every name it
        # assigns a LOCAL, so reading these from globals() alone picked up the
        # module-level None placeholders -- and the worker passed None where
        # crispritz.py expected a PAM file. The names are the same; the scope is not.
        # PUBLISHED, not merged from locals. main() derives build_pam/build_pam_arg;
        # holding them only as locals works for the workers (the merge below used to
        # carry them) but leaves the module globals at None for any PARENT-side helper
        # that reads them -- which is precisely how the sibling script lost its
        # fake-indel window warning. Publishing them makes the two views one.
        globals().update(build_pam=build_pam, build_pam_arg=build_pam_arg)
        _cfg = {k: globals()[k] for k in WORKER_GLOBALS}
        _unset = sorted(k for k, v in _cfg.items() if v is None)
        if _unset:
            sys.exit("pool_index_indels: not configured: %s. These are read by the "
                     "index workers and are still at their import-time placeholder."
                     % ", ".join(_unset))
        with Pool(processes=int(ncpus), initializer=_init_worker,
                  initargs=(_cfg,)) as pool:
            statuses = pool.map(index_indels, chrs)
        if left_out:
            # (where those contigs alone have indels nothing has made the index's directory,
            # and build-index-only would take it for a failed build)
            os.makedirs(os.path.join("genome_library", f"{_index_pam(build_pam)}_{bMax}_{ref_name}"
                                     f"+{vcf_name}_INDELS"), exist_ok=True)
    finally:
        if own_dir:
            shutil.rmtree(own_dir, ignore_errors=True)

    # A chromosome whose index-genome failed (a buildTST error, an OOM kill) leaves its
    # part of the _INDELS index absent or partial: say so by the exit status, which
    # build-index-only checks before it puts the index in place. (The search goes by
    # the engine's error on stderr instead; this line goes to stdout.)
    failed = sorted(c for c, s in zip(chrs, statuses) if s)
    if failed:
        print("Indexing failed for INDELs in", ", ".join(failed), flush=True)
        sys.exit(1)


    # os.system('echo "Indexing INDELs End: '+datetime.now().strftime('%Y-%m-%d %H:%M:%S')+'" >> '+output_folder+'/../log.txt')



if __name__ == "__main__":
    main()
