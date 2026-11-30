#!/usr/bin/env python
from math import trunc
from operator import index
import itertools
import sys
import bisect
import json
import gzip
import os
import numpy as np
import pandas as pd
import time

# Tier-0 compact variant registry (CRISPRme+ dictless redesign). GUARDED /
# lazy: an old deploy may not ship tier0_registry, and most installs have no
# registry at all -- in either case ``t0_reg`` stays None and the legacy dict
# path is used unchanged. Import failure NEVER breaks the legacy path.
try:
    import tier0_registry as t0_reg
except Exception:  # module absent in an old deploy -> legacy path only
    t0_reg = None
# Tier-1 compact per-sample GENOTYPE tier (CRISPRme+ dictless redesign, Phase 2).
# GUARDED / lazy exactly like tier0_registry: an old deploy may not ship
# tier1_genotypes, and most installs have no genotype tier at all -- in either
# case ``t1_gt`` stays None and ``mygt`` stays None, so the Samples column is
# reconstructed from the per-sample dict (legacy/augment path) unchanged. Import
# failure NEVER breaks the legacy or registry paths.
try:
    import tier1_genotypes as t1_gt
except Exception:  # module absent in an old deploy -> no genotype tier
    t1_gt = None
# Pure, side-effect-free retrieveFromDict machinery (importable / unit-tested in
# isolation). This module has no hard dependency on tier0_registry, so its import
# cannot break the legacy path either.
import simple_analysis_registry as _sar
# One position's genotypes read against each ALT's own allele index (stdlib, pure).
import site_alleles as _site
# The phased indel genotype store's format and the merge of an indel it holds twice.
import build_indel_genotypes as _big
# The ambiguity budget: how many sequences a window spells (its bits), the hyperdense flag,
# and the ambiguous columns an alignment rests on. Pure and stdlib-only, like _sar.
import window_density as _wd
# Position-aware CFD bulge penalty (2.8.0). Core dependency; if a very old deploy lacks
# it, fall back to a trivial pass-through so scoring never breaks (bulges then revert to
# the previous free-pass behaviour rather than raising).
try:
    from bulge_cfd_penalty import cfd_score_bulge_aware as _cfd_bulge_aware
except Exception:  # pragma: no cover - module always shipped alongside
    _cfd_bulge_aware = None
# Clean-room CFD base scorer + its JSON tables (own implementation of Doench et al.,
# Nat. Biotechnol. 2016). This replaces the inherited calc_cfd/revcom/get_mm_pam_scores
# that used to live in this module; cfd_score_bulge_aware uses it as the mismatch-only base.
from cfd_score import cfd as _cfd_clean, cfd_tables as _cfd_tables
# ADDITIVE combination-aware population summary (Phase 3) + its companion-file writer
# (Phase 3c). GUARDED / lazy exactly like tier0_registry: an old deploy may not ship
# these -- in that case they stay None and the companion population-summary TSV is
# simply NOT written. Import failure NEVER breaks the legacy, registry, or genotype
# paths, and the companion file is ADDITIVE (a separate TSV next to the output stem,
# gated on ``myreg`` -- it never touches the bestMerge/altMerge/integrated_results
# columns or the Samples column).
try:
    import population_summary as _popsum
    import population_summary_companion as _popsum_companion
    import tier0_compile as _t0c
except Exception:  # any module absent in an old deploy -> no companion summary
    _popsum = None
    _popsum_companion = None
    _t0c = None
# ADDITIVE observed-haplotype enumerator (dict-less multi-variant path). GUARDED /
# lazy exactly like the tiers above: an old deploy may not ship it, and it is ONLY
# consulted on the ``mygt is not None`` dict-less branch. When absent, ``_obshap``
# stays None and iupac_decomposition takes the BYTE-IDENTICAL legacy dict path (dict
# decode + haplotype_check peel + greedy cap) unchanged. Its companion phase-
# confirmation TSV is ADDITIVE (a separate file next to the output stem) so it never
# touches the bestMerge/Samples columns or the downstream positional parsers.
try:
    import observed_haplotypes as _obshap
    import phase_confirmation_companion as _phase_companion
    import carrier_zygosity_companion as _zyg_companion
    import snp_snp_cooc_companion as _snpsnp_companion
except Exception:  # module absent in an old deploy -> legacy dict path only
    _obshap = None
    _phase_companion = None
    _zyg_companion = None
    _snpsnp_companion = None
# 2.10.0: a SNP row's carrier whose haplotype holding the row's SNPs also holds an indel
# that changes the target's bases does not have the row's sequence there (the enriched
# genome holds SNPs only, so the carriers come from SNP genotypes). In a per-sample
# search such a carrier leaves the row, read on the phased indel genotype store the
# indel post-analysis already reads (analisi_indels_NNN.py: the 2.8.1 rule for an indel
# row's second indel). Guarded like the tiers above: without the module there is no
# filter and the rows are those of 2.8.1.
try:
    import indel_snp_cis as _isc
except Exception:  # module absent in an old deploy -> no filter
    _isc = None
# 2.10.0: the exact haplotype pre-check of a per-sample search and the K-skip of a capped
# population-level one (haplotype_precheck: pure, stdlib), and the CRISPR-Bulge scoring of a
# batch of rows, shared with the indel post-analysis and the merge of a post-analysis cut
# into pieces (cbulge_rows).
import haplotype_precheck as _hpc
import cbulge_rows as _cbr
import analysis_notes as _notes
# and the dictionary copy a post-analysis in pieces reads (postproc_pool: stdlib)
import postproc_pool as _pp

# Two-pass POPULATION-LEVEL analysis (docs/DESIGN_2.5.1_two_pass_fast_mode.md) -- the
# DEFAULT since 2.5.3. Driven by the internal CRISPRME_FAST_MODE env var ("1" = default
# population-level; "0" = per-sample genotype resolution, i.e. `crisprme.py ... --per-sample`)
# propagated down the post-analysis script chain. When ON (population-level), every IUPAC
# window emits a SINGLE worst-POSSIBLE representative off-target (the greedy min-mismatch /
# max-CFD haplotype -- the same rep the shipped code already builds for dense
# `CRISPRME_IUPAC_CAP` windows) instead of enumerating the 2^k haplotype lattice / the
# observed per-sample haplotypes -- the enumeration-free fix for the intractable dense-panel
# post-analysis (49h+). When OFF (--per-sample), the observed-haplotype enumeration runs.
# Guarded import so an old deploy without the module (or the var unset) is byte-identical to
# the legacy per-sample path. Default when the var is unset (standalone run): per-sample.
try:
    import twopass_emit as _twopass_emit
except Exception:  # module absent -> population-level path unavailable, legacy path unchanged
    _twopass_emit = None
_FAST_MODE = bool(int(os.environ.get("CRISPRME_FAST_MODE", "0") or "0")) and \
    _twopass_emit is not None
# The second (ML) score column is CRISPR-Bulge (the legacy RandomForest scorer was retired). CRISPRME_SCORER_SELECT
# is kept only so the report/web can label the column; scoring always uses CRISPR-Bulge.
_SCORER_SELECT = os.environ.get("CRISPRME_SCORER_SELECT", "crispr-bulge").lower()
# 2.5.2 LOSSLESS-DENSE (CRISPRME_LOSSLESS_DENSE). In a CAPPED dense window the min-mismatch
# greedy representative can be a strict SUBSET of a genuine carried haplotype (an mm-neutral/
# raising alt is left at the reference), so an off-target that needs >=4 co-occurring variants
# on ONE haplotype is dropped -- the "don't miss a region" invariant is violated. When ON, the
# registry-only (sites-only) path additionally emits the co-located variant UNION as an extra
# level-0 entry (the maximal PUTATIVE haplotype), gated by the finalizer's own mm/PAM budget so
# nothing over-budget or PAM-invalid is emitted (no phantom rows).
#
# DEFAULT = ON. The effect is SCOPED to ``registry_only_mode`` (the emission gate below also
# requires it), so this is BYTE-IDENTICAL for every genotyped / legacy / dict install -- those
# never enter the registry-only branch, and the genotyped path is already lossless via the
# observed enumerator. It changes ONLY the sites-only (e.g. mega) path, where it fulfils the
# "don't miss a region" invariant that a min-mismatch-only representative would otherwise break.
# Set CRISPRME_LOSSLESS_DENSE=0 to opt OUT (sites-only reverts to greedy-representative-only).
_env_ld = os.environ.get("CRISPRME_LOSSLESS_DENSE")
_LOSSLESS_DENSE = True if _env_ld is None else bool(int(_env_ld or "0"))
# The co-located union takes one alt of a column: one union per choice of alt at the
# columns that hold two or three, while that makes at most this many unions a window (a
# sites-only dataset's) or a sample (a PUTATIVE sample's above CRISPRME_IUPAC_CAP
# variants, observed_haplotypes).
_MAX_UNIONS = 16
# Accumulator for the ADDITIVE phase-confirmation companion TSV (one row per emitted
# dict-less variant off-target: identity columns + CONFIRMED/PUTATIVE). Populated ONLY
# on the ``mygt is not None`` branch; dead/empty on every legacy install so the
# legacy path stays allocation-identical, not just byte-identical.
_phase_confirmation_rows = []
_phase_confirmation_keys = set()
# the zygosity companion's twin collectors: one row per dict-less variant off-target
# whose haplotype was PHASE-RESOLVED, carrying each carrier's copy count
_zygosity_rows = []
_zygosity_keys = set()
# 2.5.2 SNP+SNP co-occurrence companion accumulator (one row per emitted variant
# off-target that USES >=2 co-occurring SNP alt alleles). Populated from BOTH the
# observed enumerator (CONFIRMED/PUTATIVE) and the registry-only/capped finalizer
# (PUTATIVE); gated on ``myreg`` so a legacy dict install stays allocation-identical.
_snp_snp_cooc_rows = []
_snp_snp_cooc_keys = set()

# Module-level dictless state, DEFAULTED here in the import prologue so
# retrieveFromDict() / _collect_variant_off_target() / _write_population_summary_
# companion() always resolve these globals (they are read, not assigned, inside
# those functions). The real detection block further down (guarded on sys.argv,
# after inFasta is opened) RE-BINDS them to a live RegistryReader / GenotypeReader
# when a Tier-0 registry / Tier-1 genotype store is on disk; absent that, they stay
# None and every dictless hook is a byte-identical no-op on the legacy path. This
# prologue default also lets the pure-function unit tests (which AST-load only the
# code before ``inFasta = open(...)``) drive retrieveFromDict without the runtime
# module body -- e.g. test_phased_haplotype's iupac_decomposition round-trip.
myreg = None
mygt = None
# The indels of the phased indel genotype store near this chromosome's SNP targets
# (_SnpRowIndels), read at run time in a per-sample search only; None (population-level,
# no store, CRISPRME_INDEL_SNP=0, an old deploy, the unit-test harness): no SNP row loses
# a carrier, as in 2.8.1. _dict_keys_read: the dictionary keys the run read (an absent
# one of them is a position with no SNP); None when no dictionary was read.
_snp_indels = None
_dict_keys_read = None
_snp_site_cache = {}
_snp_indel_stats = {"targets": 0, "listings": 0, "gone": 0, "putative": 0, "kept": 0}
# Registry-only install (Tier-0 registry present, NO per-sample dict, NO genotype
# tier -- e.g. a `--no-genotypes` download). Computed once after tier detection;
# when True the variant finalizer emits degraded off-target rows (empty Samples ->
# "NA") instead of dropping the site (#136). Default False keeps every other mode
# (legacy, registry+dict, dictless-with-genotypes) byte-identical.
registry_only_mode = False
# A registry-only install whose registry is a sites-only one (the mega's), read from its
# VCF rather than from what the enrichment coded. Computed with registry_only_mode.
_sites_only_registry = False

# --max-degeneracy (complete-search sets CRISPRME_MAX_DEGENERACY; -1, its default, is none):
# the ambiguous columns a reported SNP row may rest on (window_density.degeneracy). A
# worst-case alignment is cut back to the strongest within it (twopass_emit.
# cut_to_degeneracy); any other row resting on more is withheld, unless its carriers hold its
# variants together on one phased haplotype. Counted for the note at the end.
MAX_DEGENERACY = int(os.environ.get("CRISPRME_MAX_DEGENERACY", "-1") or "-1")
_degeneracy_counts = {"cut": 0, "withheld": 0}
# The windows the high-variant-density BED lists, one line each, by (start, end, guide):
# those of every raw target whose letters spell more than 2^CRISPRME_IUPAC_CAP sequences, or
# 2^HYPERDENSE_BITS or more, read from the raw target before the pre-check or the K-skip
# below decide anything (_record_dense_window). And the four-allele positions (Q) of the
# windows the search reported, 0-based, for <out>.four_allele_positions.bed. Both are
# written at the end.
_hvdr_records = {}
_four_allele_positions = set()
# 2.10.0, the exact haplotype pre-check (per-sample; haplotype_precheck): a raw target no
# sample's genotypes can produce gives no variant row, so it is not expanded and only its
# reference row is written. The K-skip (a population-level search with --max-degeneracy K)
# skips the same way a raw target every row of which rests on more than K ambiguous
# columns. CRISPRME_HAPLOTYPE_PRECHECK=0 (complete-search --no-haplotype-precheck) turns
# both off (as do false, no and off, in any case: haplotype_precheck.switch_on). Counted for
# the stdout note at the end.
_PRECHECK = _hpc.switch_on(os.environ, "CRISPRME_HAPLOTYPE_PRECHECK")
_precheck_stats = {"seen": 0, "skipped": 0, "kseen": 0, "kskipped": 0}
# The samples of a run as bits of Python integers (haplotype_precheck.SampleBits), the
# genotypes each variant column of a raw target reads, by (position, letter), and the
# carriers of each dense window the BED lists, by (start, letters): every raw target of a
# window reads the same ones.
_sample_bits = _hpc.SampleBits()
_column_cache = {}
_window_carrier_cache = {}
# 2.10.0, option P: a post-analysis cut into pieces (pool_post_analisi_snp.py) runs this
# script once a piece, with CRISPRME_POSTPROC_PIECE=1. Its rows' CRISPR-Bulge scores are
# then left to the merge of the pieces (merge_pieces.py), which scores them in exactly the
# batches one process forms: the rows go to <out>.cbulge_rows.jsonl with their input line.
_PIECE = os.environ.get("CRISPRME_POSTPROC_PIECE", "0") == "1"
# A piece analyses the lines first..last (1-based, the header not counted) of the
# chromosome's whole cluster file, CRISPRME_POSTPROC_RANGE="first:last", and starts up
# exactly as one process does over the whole file (the spans of every line, the phased
# indel store read around them, the dictionary keys they need), so that each of its lines
# is analysed as one process analyses it. The dictionary keys are read from
# CRISPRME_POSTPROC_DICT, a copy of the chromosome's dictionary holding only those keys
# (and its phasing), which the pool writes once a chromosome by running this script with
# CRISPRME_POSTPROC_PREPARE=<that copy>: it starts up, writes the copy and stops. The copy
# is JSON (postproc_pool.write_dict_copy), which loads as data whoever wrote the file.
_RANGE = None
if os.environ.get("CRISPRME_POSTPROC_RANGE"):
    _first, _last = os.environ["CRISPRME_POSTPROC_RANGE"].split(":")
    _RANGE = (int(_first), int(_last))
_PREPARE = os.environ.get("CRISPRME_POSTPROC_PREPARE") or None
_DICT_COPY = os.environ.get("CRISPRME_POSTPROC_DICT") or None


# For scoring of CFD And Doench
tab = str.maketrans("ACTGRYSWMKHDBVactgryswmkhdbv", "TGACYRSWKMDHVBtgacyrswkmdhvb")

# The codes of a variant position in the enriched genome: the IUPAC ambiguity codes, and Q,
# a position whose reference base and SNP ALTs hold all four bases (CRISPRitz 2.10.0; N
# stays an assembly gap, which matches nothing and is never written for a variant).
iupac_nucleotides = set("RYSWKMBDHVQryswkmbdhvq")
iupac_code_set = {
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "r": {"A", "G"},
    "y": {"C", "T"},
    "s": {"G", "C"},
    "w": {"A", "T"},
    "k": {"G", "T"},
    "m": {"A", "C"},
    "b": {"C", "G", "T"},
    "d": {"A", "G", "T"},
    "h": {"A", "C", "T"},
    "v": {"A", "C", "G"},
    "Q": {"A", "C", "G", "T"},
    "q": {"A", "C", "G", "T"},
    "A": {"A"},
    "T": {"T"},
    "C": {"C"},
    "G": {"G"},
    "a": {"a"},
    "t": {"t"},
    "c": {"c"},
    "g": {"g"},
    "N": {"A", "T", "G", "C"},
}


iupac_code = {
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "r": ("A", "G"),
    "y": ("C", "T"),
    "s": ("G", "C"),
    "w": ("A", "T"),
    "k": ("G", "T"),
    "m": ("A", "C"),
    "b": ("C", "G", "T"),
    "d": ("A", "G", "T"),
    "h": ("A", "C", "T"),
    "v": ("A", "C", "G"),
    "Q": ("A", "C", "G", "T"),
    "q": ("A", "C", "G", "T"),
    "N": ("A", "T", "C", "G"),
}


def reverse_complement_table(seq):
    return seq.translate(tab)[::-1]


class reversor:
    """
    Nel caso debba ordinare più campi però con reverse diversi, eg uno True e l'altro False, posso usare questa classe nella chiave per
    simulare il contrario del reverse applicato
    """

    def __init__(self, obj):
        self.obj = obj

    def __eq__(self, other):
        return other.obj == self.obj

    def __lt__(self, other):
        return other.obj < self.obj


# ADDITIVE (Phase 3c) companion population-summary collection. We accumulate, per
# chromosome, one record per VARIANT off-target (identity columns + the creating SNP
# column) so a companion population-summary TSV can be written at the end WITHOUT
# perturbing the bestMerge output. Deduped by the bestMerge identity key so
# per-haplotype / per-score duplicate rows collapse to a single companion row. This
# collection is only ever CONSUMED when ``myreg`` is present (see the guarded write
# at the end); otherwise it is harmless dead data and no companion file is written.
_variant_off_targets = []
_variant_off_target_keys = set()

# Column indices in a finalized target line (see ``header`` below):
#   3=Chromosome  4=Position  6=Direction  1=crRNA  2=DNA  17=SNP
_OT_COL = {
    "Chromosome": 3,
    "Position": 4,
    "Direction": 6,
    "crRNA": 1,
    "DNA": 2,
    "SNP": 17,
}


def _collect_variant_off_target(final_line):
    """Record a VARIANT off-target's identity + creating-SNP columns for the
    companion population summary. PURE w.r.t. ``final_line`` (reads, never mutates).

    Guarded: any malformed line (short list, non-string SNP) is silently skipped so
    this ADDITIVE bookkeeping can never break the finalization loop. Deduped by the
    bestMerge identity key (Chromosome, Position, Direction, crRNA, DNA, SNP) so the
    per-haplotype / CFD-vs-CRISPR-Bulge duplicate rows collapse to one companion row.

    Gated on the Tier-0 registry (and the companion module) being present: on a
    legacy / dict-only install the companion is never written, so accumulating this
    per-chromosome set+list would be dead RAM on the hot finalization loop -- which
    matters given this pipeline's OOM history on genome-wide searches. Returning
    early here keeps the legacy path ALLOCATION-identical, not just byte-identical.
    ``myreg`` (module scope) is bound before the target loop that drives this."""
    if myreg is None or _popsum_companion is None:
        return
    try:
        rec = {name: final_line[idx] for name, idx in _OT_COL.items()}
    except Exception:
        return
    key = (rec["Chromosome"], rec["Position"], rec["Direction"], rec["crRNA"],
           rec["DNA"], rec["SNP"])
    if key in _variant_off_target_keys:
        return
    _variant_off_target_keys.add(key)
    _variant_off_targets.append(rec)


def _column_alleles(code, ref_base, alts, chr_pos=None):
    """The alts of a position that the target's own column ``code`` stands for (#139).

    The genotype sources return EVERY alt at a genomic position, but the column encodes
    exactly the reference base and the alts CRISPRitz used for THIS off-target. At a
    bulge boundary a position-keyed alt that the column does NOT permit would steer
    the decomposition to the wrong allele and drop the real variant-bulge off-target,
    so only alts representable by the code are kept. Where the alts are those the
    enrichment coded -- the dictionary's, and the tiers compiled from it -- that is a
    no-op at every non-bulge column. A sites-only registry is read from its VCF, every
    record of it, so it lists alts the enrichment never coded: the legacy decomposition
    takes all of them there, as up to 2.8.1, without this filter
    (``_sites_only_registry``). A Q permits every base, so it says
    nothing about which position it codes: its alts are kept only where the position
    is one whose reference base and alts hold all four bases (the only position Q
    codes), and none elsewhere. An ALT that no sample carries counts, as CRISPRitz
    codes it: the dictionary lists it, and the Tier-0 registry, which holds no record
    of it, lists the 0-based ``chr_pos`` as such a position itself
    (``RegistryReader.four_base``). Q is the four bases, as every other code is the
    bases it names: an ALT that is no base (the '*' of a spanning deletion, which the
    dictionary of CRISPRitz 2.10.0 lists) is no allele of it. Never invents a carrier
    -- only removes a target-inconsistent alt."""
    if code in ("Q", "q"):
        held = {str(ref_base).upper()} | {a.upper() for a in alts}
        if {"A", "C", "G", "T"} <= held or (
                myreg is not None and chr_pos is not None
                and myreg.four_base(chr_pos + 1)):
            return {a for a in alts if a in iupac_code_set[code]}
        return set()
    allowed = iupac_code_set.get(code)
    if allowed is None:
        return set(alts)
    return {a for a in alts if a in allowed}


def retrieveFromDict(chr_pos):
    """Return the 5-tuple (snp_list, sample_list, rsID_list, AF_list, snp_info_list)
    for a candidate off-target position.

    ADDITIVE Tier-0/Tier-1 wiring: the PURE selection-matrix logic lives in
    ``simple_analysis_registry.retrieve_5tuple`` (importable / unit-tested in
    isolation). Here we only supply the module-level registry reader (``myreg``,
    or None), the genotype-tier reader (``mygt``, or None), the raw ``mydict``
    entry for this position (or None if absent), and the current chromosome. When
    ``myreg`` is None this is BYTE-IDENTICAL to the legacy behavior; when a
    registry is present but the per-sample dict is ABSENT and ``mygt`` is present,
    the Samples column is reconstructed from the genotype tier (true dictless).
    The dict entry is detected with the SAME bare-subscript try/except as the
    original so "present" vs "absent" is decided identically."""
    # ``entry is None`` is the sentinel for "the dict had no entry for this
    # position" (legacy except-branch). A present entry (even a malformed one) is
    # passed through verbatim so the legacy decode -- including its IndexError on a
    # malformed value -- is unchanged.
    try:
        entry = mydict[current_chr + "," + str(chr_pos + 1)]
    except Exception:
        entry = None
    global_gid = t0_reg.GLOBAL_GROUP_ID if t0_reg is not None else "global"
    return _sar.retrieve_5tuple(
        myreg, entry, current_chr, chr_pos, global_gid, gtreader=mygt
    )


def _aligned_mm(seq_prerevert, realTarget, guide_no_pam, revert):
    """Mismatch count of an ungapped, pre-revert candidate sequence against the
    guide, mirroring the finalization below: reverse-complement on the minus
    strand, re-insert bulge gaps at realTarget's '-' positions, then compare the
    protospacer window to guide_no_pam. Used by the high-variant-density greedy
    representative (validated == brute-force argmin over all allele combinations)."""
    seq = (
        reverse_complement_table("".join(seq_prerevert))
        if revert
        else "".join(seq_prerevert)
    )
    t = list(seq)
    for pos, ch in enumerate(realTarget):
        if ch == "-":
            t.insert(pos, "-")
    window = t[pos_beg:pos_end]
    mm = 0
    for i, ch in enumerate(window):
        if i < len(guide_no_pam) and ch != "-" and ch.upper() != guide_no_pam[i]:
            mm += 1
    return mm


def _aligned_pam_misses(seq_prerevert, realTarget, revert):
    """Number of PAM positions of an ungapped, pre-revert candidate sequence whose base
    the PAM does not allow, the sequence aligned as ``_aligned_mm`` aligns it (the
    finalizer drops a candidate with any)."""
    seq = (
        reverse_complement_table("".join(seq_prerevert))
        if revert
        else "".join(seq_prerevert)
    )
    t = list(seq)
    for pos, ch in enumerate(realTarget):
        if ch == "-":
            t.insert(pos, "-")
    return sum(1 for i, ch in enumerate(t[pam_begin:pam_end])
               if ch.upper() not in iupac_code_set[pam[i]])


def _ref_with_bulges(refSeq_final, realTarget, guide_no_pam):
    """The REFERENCE alignment an alt row carries in its Reference column, built exactly
    as the legacy (dictionary-path) block of iupac_decomposition builds it: the strand-
    corrected reference window with realTarget's RNA-bulge gaps ('-') re-inserted, then
    every protospacer base that differs from the guide lower-cased (a DNA-bulge column,
    '-' in the guide, keeps its base as it is).

    The lower case is load-bearing downstream: resultIntegrator counts the REF seed /
    non-seed mismatches from it, and CRISPRme_plots / CRISPRme_plots_personal count the
    REF mismatches from it. Only [pos_beg:pos_end] (the protospacer) is touched, so the
    PAM bases stay upper case and the iupac_code_set lookups of the PAM-creation check
    on this string keep working. CFD and CRISPR-Bulge upper-case their input, so the
    scores do not depend on the case."""
    ref = list(refSeq_final)
    for pos, char in enumerate(realTarget):
        if char == "-":
            ref.insert(pos, "-")
    for position_t, char_t in enumerate(ref[pos_beg:pos_end]):
        if char_t.upper() != guide_no_pam[position_t]:
            if guide_no_pam[position_t] != "-":
                ref[pos_beg + position_t] = char_t.lower()
    return "".join(ref)


def _aligned_target(seq_prerevert, realTarget, revert):
    """A pre-revert candidate sequence as the finalizer aligns it: reverse-complemented on the
    minus strand, with realTarget's bulge gaps ('-') re-inserted."""
    seq = (
        reverse_complement_table("".join(seq_prerevert))
        if revert
        else "".join(seq_prerevert)
    )
    t = list(seq)
    for pos, ch in enumerate(realTarget):
        if ch == "-":
            t.insert(pos, "-")
    return t


def _decomposition_path(n_seq):
    """Which decomposition iupac_decomposition runs on a raw target whose window spells
    ``n_seq`` sequences: "observed" (the observed-haplotype enumeration: the dict-less tiers,
    or a per-sample window over CRISPRME_IUPAC_CAP on the classic dictionaries), "dict" (the
    dictionary lattice of every combination its carriers share), or "capped" (the
    dictionary path's greedy worst-case alignment: a population-level search, or a window
    over the cap with no observed path)."""
    modules = _obshap is not None and _popsum is not None and _t0c is not None
    if mygt is not None and modules:
        return "observed"
    if (not _FAST_MODE and not registry_only_mode and IUPAC_CAP >= 0 and modules
            and _wd.over_cap(n_seq, IUPAC_CAP)):
        return "observed"
    return "capped" if (_FAST_MODE or _wd.over_cap(n_seq, IUPAC_CAP)) else "dict"


def _column_genotypes(pos0, code):
    """The ALTs the decomposition may put at the variant column of the forward-strand
    position ``pos0`` whose letter is ``code``, as [(alt, listed, carriers)]: ``listed``
    the mask (haplotype_precheck.SampleBits) of the samples its genotype source lists for
    the ALT, ``carriers`` of those whose genotype read against the ALT's own allele index
    holds it (a "1" token, as the observed path reads it). The ALTs are those the column's
    letter stands for (_column_alleles, #139); on a sites-only registry every ALT of the
    position, as the dictionary path takes them there. Read once a position and letter."""
    key = (pos0, code.upper())
    hit = _column_cache.get(key)
    if hit is not None:
        return hit
    snps, samples, _rs, _af, _info = retrieveFromDict(pos0)
    ref_base = genomeStr[pos0] if 0 <= pos0 < len(genomeStr) else "N"
    admitted = (set(snps) if _sites_only_registry
                else _column_alleles(code, ref_base, snps, pos0))
    gt_maps = []
    for i, elem in enumerate(snps):
        gt_map = {}
        for tok in samples[i]:
            if ":" in tok:
                sid, gt = tok.split(":", 1)
            else:
                sid, gt = tok, ""
            gt_map[sid.strip()] = gt.strip()
        gt_maps.append((elem, gt_map))
    listed_maps = [dict(m) for _e, m in gt_maps]
    gt_maps = _site.per_alt_entries(gt_maps)
    parse = _popsum.parse_haplotypes if _popsum is not None else None
    ploidy_of = _t0c.ploidy_of_for_chrom(current_chr) if _t0c is not None else None
    out = []
    for i, elem in enumerate(snps):
        if elem not in admitted:
            continue
        listed = _sample_bits.mask(listed_maps[i])
        if parse is not None and ploidy_of is not None:
            held = [sid for sid, gt in gt_maps[i][1].items()
                    if any(t == "1" for t in parse(gt, ploidy_of(sid, None)))]
            carriers = _sample_bits.mask(held)
        else:
            carriers = listed
        out.append((elem, listed, carriers))
    if len(_column_cache) > 200000:
        _column_cache.clear()
    _column_cache[key] = out
    return out


def _variant_columns_of(split):
    """(start, letters, refSeq, revert, [pos_c]) of a raw target: its forward-strand start,
    letters (reverse-complemented on the minus strand), reference window, and the columns of
    its letters the decompositions read: an IUPAC code inside the reference window (a window
    cut at the chromosome's end has none past it)."""
    start = int(split[4])
    letters = split[2].replace("-", "")
    refSeq = genomeStr[start: start + len(letters)].upper()
    revert = split[6] == "-"
    if revert:
        letters = reverse_complement_table(letters)
    cols = [pos_c for pos_c, c in enumerate(letters)
            if c in iupac_code and pos_c < len(refSeq)]
    return start, letters, refSeq, revert, cols


def _record_dense_window(split):
    """List the window of a raw target in <out>.high_variant_density_regions.bed when its
    letters spell more than 2^CRISPRME_IUPAC_CAP sequences, or 2^HYPERDENSE_BITS or more:
    one line a window (start, end, guide), read from the raw target itself before the
    pre-check or the K-skip decide anything, so the file is the same with them on and off.

    The line: its span, guide, variant columns (window_density.variant_columns: every letter
    standing for two bases or more, a four-allele Q among them), the samples carrying an ALT
    there (each genotype read against its own ALT's allele index; '.' for a dataset without
    genotypes), full IUPAC protospacer (every variant column as its code, so a user can see
    all its alleles and dig into its other alignments; resultIntegrator puts it in the
    High_variant_density_region column), its bits (log2 of the sequences it spells), its
    four-allele positions (Q), and whether its rows are a ``greedy`` worst-case alignment (a
    population-level search, or the dictionary path over the cap; resultIntegrator's note then
    says so), not its carriers' own haplotypes. A window several raw targets share (one per
    alignment, or per strand) keeps the line resultIntegrator's lookup reads first, its
    ``sorted(...)[0]``: the smallest (variants, letters, bits, greedy), its letters in the
    case of one alignment (the engine writes a mismatching base in lower case)."""
    letters_raw = split[2].replace("-", "")
    n_seq = _wd.sequences(letters_raw)
    if not (_wd.over_cap(n_seq, IUPAC_CAP) or _wd.hyperdense(n_seq)):
        return
    start, letters, _refSeq, _revert, cols = _variant_columns_of(split)
    key = (start, start + len(letters), split[1].replace("-", ""))
    path = _decomposition_path(n_seq)
    if not cols:
        greedy, samples = False, "."  # nothing could be read: no carrier, no greedy row
    else:
        greedy = _FAST_MODE if path == "observed" else path == "capped"
        samples = _window_samples(start, letters, cols)
    rep = ("%d" % _wd.variant_columns(letters), letters, "%.2f" % _wd.bits(n_seq),
           bool(greedy))
    old = _hvdr_records.get(key)
    if old is None or rep < old[0]:
        _hvdr_records[key] = (rep, samples, len(_wd.four_allele_offsets(letters)), n_seq)


def _window_samples(start, letters, cols):
    """The samples carrying an ALT at the variant columns ``cols`` of the window at
    ``start`` with ``letters``, as the BED lists them (sorted, comma-joined, '.' for none)."""
    key = (start, letters.upper())
    hit = _window_carrier_cache.get(key)
    if hit is not None:
        return hit
    mask = 0
    for pos_c in cols:
        for _alt, _listed, carriers in _column_genotypes(start + pos_c, letters[pos_c]):
            mask |= carriers
    samples = ",".join(sorted(_sample_bits.samples(mask))) if mask else "."
    if len(_window_carrier_cache) > 50000:
        _window_carrier_cache.clear()
    _window_carrier_cache[key] = samples
    return samples


def _pam_admits(letter, base):
    """The finalizer's PAM test: the PAM letter admits the base."""
    return base in iupac_code_set[letter]


def _column_analysis(split, guide_no_pam, use_masks):
    """haplotype_precheck.snp_columns of a raw target, its variant columns read through
    _column_genotypes: None where it cannot be read, else (base_mm, fixes, pam_needs,
    blocked, window) with the fixing and PAM-admitted ALTs given as sample masks when
    ``use_masks`` (the listed samples: a sample the dictionary path puts on a combination is
    listed for each of its ALTs), else as ALTs; ``window`` the mask of every sample listed
    for an ALT of the window."""
    start, letters, refSeq, revert, cols = _variant_columns_of(split)
    if len(refSeq) != len(letters):
        return None
    alts_of = {}
    window = 0
    columns = []
    for pos_c in cols:
        genos = _column_genotypes(start + pos_c, letters[pos_c])
        alts_of[pos_c] = genos
        columns.append((pos_c, [g[0] for g in genos]))
        for g in genos:
            window |= g[1]
    res = _hpc.snp_columns(split[2], refSeq, revert, guide_no_pam, pam, pos_beg, pos_end,
                           pam_begin, pam_end, columns, _pam_admits)
    if res is None:
        return None
    base_mm, fixes, pam_needs, blocked = res
    if use_masks:
        def masks(pos_c, alts):
            wanted = set(alts)
            m = 0
            for alt, listed, _carriers in alts_of[pos_c]:
                if alt in wanted:
                    m |= listed
            return m
        fixes = [masks(pc, alts) for pc, alts in fixes]
        pam_needs = [masks(pc, alts) for pc, alts in pam_needs]
    return base_mm, fixes, pam_needs, blocked, window


def _filter_raw_target(split, guide_no_pam):
    """None when the raw target ``split`` is to be decomposed, else the decomposition
    path ("observed", "dict" or "capped") it would have taken, which gives it no variant row:

    * per sample (the pre-check, CRISPRME_HAPLOTYPE_PRECHECK, on the observed path and the
      uncapped dictionary path): no sample, free to put at each variant column the reference
      base or any ALT its genotype source lists for it there, reaches the budget and the PAM
      (haplotype_precheck.sample_can_produce). Every row either path writes is one of those
      choices of one sample's (a phased slot, a PUTATIVE sample's alleles, a combination of
      ALTs its carriers share), and the indel slot filter and --max-degeneracy only take rows
      away, so none is lost. Never on a registry-only dataset, whose rows need no carrier;
    * population-level with --max-degeneracy K (the K-skip): every row it would write rests on
      at most K ambiguous columns, and every row within the budget and the PAM on at least
      D_min of them (haplotype_precheck.degeneracy_floor); D_min > K, or no row possible.
    """
    n_seq = _wd.sequences(split[2].replace("-", ""))
    path = _decomposition_path(n_seq)
    if not _FAST_MODE:
        if not _PRECHECK or registry_only_mode or path == "capped":
            return None
        _precheck_stats["seen"] += 1
        res = _column_analysis(split, guide_no_pam, True)
        if res is None:
            return None
        base_mm, fix_masks, pam_masks, blocked, window = res
        need = base_mm - int(split[8]) - allowed_mms
        if not blocked and _hpc.sample_can_produce(need, fix_masks, pam_masks, window):
            return None
        _precheck_stats["skipped"] += 1
        return path
    if MAX_DEGENERACY < 0 or not _PRECHECK:
        return None
    _precheck_stats["kseen"] += 1
    res = _column_analysis(split, guide_no_pam, False)
    if res is None:
        return None
    base_mm, fixes, pam_needs, blocked, _window = res
    need = base_mm - int(split[8]) - allowed_mms
    floor = _hpc.degeneracy_floor(need, fixes, pam_needs, blocked)
    if floor is not None and floor <= MAX_DEGENERACY:
        return None
    _precheck_stats["kskipped"] += 1
    return path


def _emit_reference_only(split, guide_no_pam, path, cluster_to_save):
    """The rows of a raw target _filter_raw_target skipped: its reference row, as the
    observed path writes it (on the plus strand, within the budget and the PAM, when one of
    its variant columns could be read); the dictionary paths write none of their own."""
    if path != "observed":
        return
    _start, _letters, refSeq, revert, cols = _variant_columns_of(split)
    if not cols:
        return
    realTarget = split[2]
    refSeq_final = reverse_complement_table(refSeq) if revert else refSeq
    refSeq_with_bulges = _ref_with_bulges(refSeq_final, realTarget, guide_no_pam)
    _finalize_reference_entry(split, realTarget, refSeq_final, refSeq_with_bulges,
                              guide_no_pam, revert, cluster_to_save)


def _withheld_by_degeneracy(target_to_list, refSeq_with_bulges, guide_no_pam, confirmed):
    """True, and counted, when --max-degeneracy withholds a finalized row: it rests on more
    ambiguous columns than MAX_DEGENERACY (window_density.degeneracy of the aligned row
    against its aligned reference) and its carriers do not confirm it (``confirmed``: they
    hold its variants together on one phased haplotype)."""
    if MAX_DEGENERACY < 0 or confirmed:
        return False
    if _wd.degeneracy(target_to_list, refSeq_with_bulges, guide_no_pam, pam, pos_beg,
                      pos_end, pam_begin, pam_end) <= MAX_DEGENERACY:
        return False
    _degeneracy_counts["withheld"] += 1
    return True


def _cut_to_degeneracy(rep, columns, refSeq, realTarget, refSeq_with_bulges, guide_no_pam,
                       revert, rank_fn):
    """A greedy worst-case representative (twopass_emit's) cut back to the strongest
    alignment resting on at most MAX_DEGENERACY ambiguous columns, ranked by ``rank_fn``
    (lowest first); ``rep`` itself when --max-degeneracy is off or it is within it."""
    if MAX_DEGENERACY < 0:
        return rep

    def _degeneracy_of(seq_list):
        return _wd.degeneracy(_aligned_target(seq_list, realTarget, revert),
                              refSeq_with_bulges, guide_no_pam, pam, pos_beg, pos_end,
                              pam_begin, pam_end)

    cut = _twopass_emit.cut_to_degeneracy(rep, columns, refSeq, MAX_DEGENERACY,
                                          _degeneracy_of, rank_fn)
    if cut is not rep:
        _degeneracy_counts["cut"] += 1
    if cut is None:
        return {"seq": list(refSeq), "carriers": set(), "info": [],
                "chosen": {col["pos_c"]: None for col in columns}}
    return cut


def _note_four_allele(split):
    """Record the four-allele positions (Q) of a reported window, 0-based on the forward
    strand (Q is its own complement, so a minus-strand window is only read backwards)."""
    window = split[2].replace("-", "")
    if split[6] == "-":
        window = window[::-1]
    start = int(split[4])
    for offset in _wd.four_allele_offsets(window):
        _four_allele_positions.add(start + offset)


# The header of <out>.high_variant_density_regions.bed (resultIntegrator and the report read
# its columns by place).
HVDR_HEADER = ("#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\tiupac_protospacer\tbits"
               "\tfour_allele\tgreedy\n")


def hvdr_line(chrom, key, record):
    """One line of <out>.high_variant_density_regions.bed: the window ``key`` (start, end,
    guide) and its _record_dense_window ``record``."""
    (nvar, letters, bits, greedy), samples, four_allele, _n_seq = record
    return "%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%d\t%d\n" % (
        chrom, key[0], key[1], key[2], nvar, samples, letters, bits, four_allele, int(greedy))


def _write_density_notes():
    """<out>.high_variant_density_regions.bed (one line a dense window, sorted by start, end
    and guide: _record_dense_window), <out>.four_allele_positions.bed (0-based BED of the
    four-allele positions of the windows the search reported, written when there is one;
    resultIntegrator flags the rows whose window holds one), and the notes at the end of the
    chromosome (analysis_notes: those positions, the windows of the BED, the pre-check or the
    K-skip, --max-degeneracy, the SNP rows' carriers an indel takes off; stdout only: any
    stderr write fails the stage). A piece of a post-analysis cut into pieces writes no
    note: it leaves its counts in <out>.piece.json, for the merge to write the chromosome's."""
    with open(outputFile + ".high_variant_density_regions.bed", "w") as fh:
        fh.write(HVDR_HEADER)
        for key in sorted(_hvdr_records):
            fh.write(hvdr_line(current_chr, key, _hvdr_records[key]))
    if _four_allele_positions:
        with open(outputFile + ".four_allele_positions.bed", "w") as fh:
            fh.write("#chrom\tstart\tend\n")
            for p in sorted(_four_allele_positions):
                fh.write("%s\t%d\t%d\n" % (current_chr, p, p + 1))
    if _PIECE:
        return
    n_over, n_hyper = _notes.dense_window_counts(
        (r[0][1] for r in _hvdr_records.values()), IUPAC_CAP)
    _notes.write(_notes.density_lines(current_chr, os.path.basename(outputFile),
                                      len(_four_allele_positions), n_over, n_hyper,
                                      IUPAC_CAP))
    _notes.write(_notes.snp_lines(current_chr, _note_counts(), _PRECHECK, _FAST_MODE,
                                  MAX_DEGENERACY))


def _note_counts():
    """The counts the notes at the end are written from (analysis_notes.snp_counts)."""
    return {"precheck": dict(_precheck_stats), "degeneracy": dict(_degeneracy_counts),
            "snp_indel": dict(_snp_indel_stats)}


def _record_phase_confirmation(final_line, phase_state):
    """Record one dict-less variant off-target's identity + CONFIRMED/PUTATIVE flag
    for the ADDITIVE phase-confirmation companion TSV. PURE w.r.t. ``final_line``
    (reads, never mutates). Deduped by the SAME bestMerge identity key the population-
    summary companion uses, so per-haplotype / CFD-vs-CRISPR-Bulge duplicates collapse to one
    row. GATED on the dict-less branch (mygt present); a no-op collection otherwise."""
    try:
        rec = {name: final_line[idx] for name, idx in _OT_COL.items()}
    except Exception:
        return
    key = (rec["Chromosome"], rec["Position"], rec["Direction"], rec["crRNA"],
           rec["DNA"], rec["SNP"])
    if key in _phase_confirmation_keys:
        return
    _phase_confirmation_keys.add(key)
    rec["Phase_Confirmation"] = phase_state
    _phase_confirmation_rows.append(rec)


def _record_zygosity(final_line, carrier_slots):
    """Record one off-target's per-carrier COPY COUNT for the additive zygosity
    companion. PURE w.r.t. ``final_line`` (reads, never mutates).

    WHY A COMPANION AND NOT A COLUMN. The count belongs beside the carrier list, but
    ``Variant_samples_`` is read by every downstream consumer as a plain comma list of
    sample ids, and both scorers address ``final_line`` by NEGATIVE INDEX -- so neither
    reshaping that cell nor appending a column is safe. The phase flag solved the same
    problem the same way, and this is deliberately its twin: same identity key, same
    gate, same out-of-band file.

    EMPTY FOR AN UNPHASED SAMPLE, by construction. carrier_slots is populated only for a
    CONFIRMED (phase-resolved) haplotype; an unphased individual's haplotypes are not
    resolved, so there is no "copies of THIS haplotype" to record and none is invented.
    """
    if not carrier_slots or _zyg_companion is None:
        return
    try:
        rec = {name: final_line[idx] for name, idx in _OT_COL.items()}
    except Exception:
        return
    key = (rec["Chromosome"], rec["Position"], rec["Direction"], rec["crRNA"],
           rec["DNA"], rec["SNP"])
    if key in _zygosity_keys:
        return
    _zygosity_keys.add(key)
    # "sample:copies", sorted, so the cell reads like the carrier list beside it.
    cell, hom, het = _zyg_companion.summarise(carrier_slots)
    rec["Carrier_copies"] = cell
    rec["N_homozygous"] = str(hom)
    rec["N_heterozygous"] = str(het)
    _zygosity_rows.append(rec)


def _record_snp_snp_cooc(final_line, phase_state):
    """Record one variant off-target that USES >=2 co-occurring SNP alt alleles for the
    ADDITIVE SNP+SNP co-occurrence companion. PURE w.r.t. ``final_line`` (reads, never
    mutates). GATED on ``myreg`` (a variant-aware 2.5.x install) so a legacy dict install
    stays allocation-identical. Deduped by the SAME identity key as the phase companion.

    final_line[15]/[16]/[17] carry the creating SNPs' rsIDs / AFs / positions (comma-
    joined for a multi-SNP haplotype); final_line[12] carries the carrier samples (or the
    "NA" sentinel on the registry-only path). We emit a row ONLY when >=2 DISTINCT SNP
    positions contribute -- a genuine SNP+SNP co-occurrence -- and report the min marginal
    AF as the conservative joint-AF upper bound (see the companion module). Positions,
    not variants: two alts of one position are no co-occurrence (one haplotype holds one
    allele there)."""
    if myreg is None or _snpsnp_companion is None:
        return  # GATE: no registry -> not a 2.5.x variant install -> no companion
    try:
        positions = str(final_line[17]).split(",")  # creating SNPs, <chrom>_<pos>_<ref>_<alt>
        afs = str(final_line[16]).split(",")         # creating-SNP marginal AFs
        # need >=2 DISTINCT, non-sentinel SNP positions to be a SNP+SNP co-occurrence; a
        # token is split from the right, a contig name can hold '_'
        real_pos = [p.rsplit("_", 3)[-3] if p.count("_") >= 3 else p
                    for p in positions if p not in ("", "NA", ".", "n")]
        if len(set(real_pos)) < 2:
            return
        key = (final_line[3], final_line[4], final_line[6], final_line[1], final_line[2])
        if key in _snp_snp_cooc_keys:
            return
        _snp_snp_cooc_keys.add(key)
        # min marginal AF = conservative upper bound on the joint cis AF (both phases)
        min_af = "."
        parsed = []
        for a in afs:
            try:
                parsed.append(float(a))
            except (ValueError, TypeError):
                pass
        if parsed:
            min_af = "%.6g" % min(parsed)
        carriers = str(final_line[12])
        n_carriers = (
            "NA" if carriers in ("", "NA", ".")
            else str(len([c for c in carriers.split(",") if c]))
        )
        _snp_snp_cooc_rows.append({
            "Chromosome": final_line[3], "Position": final_line[4],
            "Direction": final_line[6], "crRNA": final_line[1], "DNA": final_line[2],
            "SNP_positions": final_line[17], "rsIDs": final_line[15],
            "Phase": phase_state, "MinAF_bound": min_af,
            "N_carriers": n_carriers, "Carriers": carriers,
        })
    except Exception:  # noqa: BLE001 - companion must never break the off-target row
        return


def _finalize_observed_entry(split, realTarget, refSeq_prerevert,
                             refSeq_with_bulges, guide_no_pam, revert, seq_prerevert,
                             carriers, info, phase_state, cluster_to_save,
                             carrier_slots=None):
    """Materialize ONE observed haplotype into the finalized row + companion flag.

    Drives the EXACT same column writes (2/7/9/10/12/15/16/17), PAM check, PAM-
    creation, mm-threshold discard, Reference/33/tmp_pos appends and cluster append
    as the legacy finalization block (new_simple_analysis.py's totalDict path), so the
    scored output is byte-for-byte compatible with a dict-based variant row (same
    negative-index sentinels for CFD/CRISPR-Bulge). The CONFIRMED/PUTATIVE flag is carried
    OUT OF BAND to the companion TSV -- it is NEVER appended to ``final_line`` (that
    would shift the target[-3]/target[-4] scoring sentinels).
    """
    if not carriers:
        return
    final_line = split.copy()

    # apply strand + re-insert bulge gaps, mirroring the legacy per-key block
    if revert:
        seq_joined = reverse_complement_table("".join(seq_prerevert))
    else:
        seq_joined = "".join(seq_prerevert)
    target_to_list = list(seq_joined)
    for pos, char in enumerate(realTarget):
        if char == "-":
            target_to_list.insert(pos, "-")

    mm_new_t = 0
    tmp_pos_mms = 0
    for position_t, char_t in enumerate(target_to_list[pos_beg:pos_end]):
        if char_t.upper() != guide_no_pam[position_t]:
            mm_new_t += 1
            tmp_pos_mms = position_t
            if guide_no_pam[position_t] != "-":
                target_to_list[pos_beg + position_t] = char_t.lower()

    pam_ok = True
    for pam_chr_pos, pam_chr in enumerate(target_to_list[pam_begin:pam_end]):
        if pam_chr.upper() not in iupac_code_set[pam[pam_chr_pos]]:
            pam_ok = False

    target_pam_ref = refSeq_with_bulges[pam_begin:pam_end]
    found_creation = False
    for pos_pam, pam_char in enumerate(target_pam_ref):
        if not iupac_code_set[pam[pos_pam]] & iupac_code_set[pam_char]:
            found_creation = True

    if mm_new_t - int(split[8]) > allowed_mms:
        return
    if not pam_ok:
        return
    if _withheld_by_degeneracy(target_to_list, refSeq_with_bulges, guide_no_pam,
                               phase_state == _obshap.CONFIRMED):
        return

    final_line[2] = "".join(target_to_list)
    final_line[7] = str(mm_new_t - int(final_line[8]))
    final_line[9] = str(mm_new_t)
    if found_creation:
        final_line[10] = "".join(target_to_list[pam_begin:pam_end])
    final_line[12] = ",".join(carriers)
    tmp_matrix = np.array(info)
    if tmp_matrix.shape[0] > 1:
        final_line[15] = ",".join(tmp_matrix[:, 0])
        final_line[16] = ",".join(tmp_matrix[:, 1])
        final_line[17] = ",".join(tmp_matrix[:, 2])
    else:
        final_line[15] = str(tmp_matrix[0][0])
        final_line[16] = str(tmp_matrix[0][1])
        final_line[17] = str(tmp_matrix[0][2])
    final_line.append(refSeq_with_bulges)
    final_line.append(33)
    final_line.append(tmp_pos_mms)
    cluster_to_save.append(final_line)
    # ADDITIVE: companion phase-confirmation flag (out of band; never mutates
    # final_line so the bestMerge column count + scoring sentinels are unchanged) and
    # the ADDITIVE population-summary companion, both gated / deduped by identity.
    _record_phase_confirmation(final_line, phase_state)
    _record_zygosity(final_line, carrier_slots)
    _record_snp_snp_cooc(final_line, phase_state)
    _collect_variant_off_target(final_line)


def _finalize_reference_entry(split, realTarget, refSeq_prerevert,
                              refSeq_with_bulges, guide_no_pam, revert,
                              cluster_to_save):
    """Materialize the REFERENCE off-target of an IUPAC candidate (dict-less path).

    LOCUS-COVERAGE FIX. Legacy ``iupac_decomposition`` ALWAYS represents a candidate's
    reference off-target: every alt row it emits embeds ``refSeq_with_bulges`` + the
    sentinel ``33``, and ``resultIntegrator`` resolves that embedded reference into the
    cluster's origin=ref alignment/score. The observed-haplotype path only emits real
    variant haplotypes (``enumerate_observed_haplotypes`` never yields the empty set),
    so a candidate with NO productive / in-budget observed haplotype lost its entire
    locus -- both its reference AND its alt off-targets. This helper restores the
    reference off-target for a candidate on the plus strand, exactly as the SEPARATE
    reference-genome CRISPRitz search would (a pure ``n`` / sentinel-``55`` reference
    row), so the dict-less LOCUS coverage matches the stable reports.

    A candidate on the minus strand gets no row: that search holds its alignment too
    (TRAC guide, genome-wide: not one reference alignment of this path on the minus
    strand is missing from it), and the merge step keeps one copy of an alignment. This
    used to reverse-complement ``refSeq_prerevert``, which is strand-corrected already, so
    it judged the plus-strand letters: they usually fail the gates below, but on a
    near-palindromic guide they pass, and a row went out with strand ``-`` and those
    letters (5 sites on TRAC), one more in ``Other_motifs``. With the right letters the
    row is a copy for the merge to drop, whose CRISPR-Bulge score, of another batch, can
    differ in its last digit from the reference search's and replace it (28 sites on TRAC).

    The row is a PURE reference alignment (no alt substituted). It carries the SAME
    column writes (2/7/9/10) and PAM check as ``_finalize_observed_entry``, but its
    Samples / rsID / AF / SNP markers are the LEGACY literal "n" (NOT "NA"), making the
    row byte-identical to the legacy non-IUPAC else-branch reference row that provably
    flows through the whole pipeline:
      * ``final_line[12]`` (Samples) = "n"  -> ``remove_contiguous_samples`` /
        ``merge_contiguous_targets`` classify it origin=ref via SNP(col18)=="n";
        ``remove_n_and_dots`` then rewrites the literal "n" into the literal string
        "NA", so ``resultIntegrator`` sees Samples == "NA" (origin=ref via
        target[13]=="NA") and SNP == "NA" (its target[18]!="NA" guard skips the
        variant parse). Writing "NA" here would break BOTH: pandas reads a written
        "NA" as NaN and re-serializes it as "" (empty) -> resultIntegrator enters the
        variant parse and `"".split("_")[2]` raises IndexError, and Samples ""!="NA"
        misclassifies the row origin=alt.
      * ``final_line[15/16/17]`` (rsID / AF / SNP) = "n"  -> a reference off-target
        has no creating variant; SNP[17] (col18 post-adjust) is the LOAD-BEARING
        marker the merge scripts and resultIntegrator key off.
      * the appended tail ``[ "n", 55, tmp_pos_mms ]`` -- the "n" Reference column and
        the ``55`` sentinel mark this DNA as REFERENCE (its CFD IS the ref CFD, no
        separate ref recompute), identical to the legacy non-IUPAC else-branch row.

    It applies the SAME ``mm_new_t - int(split[8]) > allowed_mms`` budget gate and
    ``pam_ok`` gate as the finalizer, so it keeps the SAME reference rows the legacy
    finalizer would keep (its level-0 seed rows share the reference allele at every
    non-variant column). It does NOT feed ``_record_phase_confirmation`` or
    ``_collect_variant_off_target`` -- the reference is not a variant off-target, so it
    must never populate the phase-confirmation or population-summary companions.
    """
    if revert:
        return

    final_line = split.copy()

    seq_joined = "".join(refSeq_prerevert)
    target_to_list = list(seq_joined)
    for pos, char in enumerate(realTarget):
        if char == "-":
            target_to_list.insert(pos, "-")

    mm_new_t = 0
    tmp_pos_mms = 0
    for position_t, char_t in enumerate(target_to_list[pos_beg:pos_end]):
        if char_t.upper() != guide_no_pam[position_t]:
            mm_new_t += 1
            tmp_pos_mms = position_t
            if guide_no_pam[position_t] != "-":
                target_to_list[pos_beg + position_t] = char_t.lower()

    pam_ok = True
    for pam_chr_pos, pam_chr in enumerate(target_to_list[pam_begin:pam_end]):
        if pam_chr.upper() not in iupac_code_set[pam[pam_chr_pos]]:
            pam_ok = False

    # SAME budget + PAM gates as the finalizer (mirrors legacy :828/:830). An over-budget
    # or PAM-failing reference is dropped EXACTLY as the legacy seed rows would be, so we
    # keep the SAME reference rows stable keeps -- no more, no less.
    if mm_new_t - int(split[8]) > allowed_mms:
        return
    if not pam_ok:
        return

    final_line[2] = "".join(target_to_list)
    final_line[7] = str(mm_new_t - int(final_line[8]))
    final_line[9] = str(mm_new_t)
    # a pure reference row never creates the PAM (no alt substituted): leave [10] as-is.
    # The reference markers MUST be the legacy literal "n" (NOT "NA"): every downstream
    # consumer keys origin=ref off the LITERAL "n" in these columns. merge scripts bin a
    # row origin=ref only when SNP(col18 post-adjust) == "n"; remove_n_and_dots then
    # rewrites that literal "n" into the literal string "NA" (via chunk.replace({"n":
    # "NA"})), which resultIntegrator reads as a REAL string -> its `target[18]!="NA"`
    # and `target[13]=="NA"` guards both hold, so no variant-parse and origin=ref.
    # Writing "NA" here instead broke both: pandas reads the written "NA" as NaN and
    # re-serializes it as "" (empty), so resultIntegrator entered the variant parse and
    # `"".split("_")[2]` raised IndexError; and Samples "NA"->"" made target[13]!="NA"
    # so the reference row was misclassified origin=alt.
    final_line[12] = "n"   # Samples  -> origin=ref (literal "n" round-trips to "NA")
    final_line[15] = "n"   # rsID  (reference: no creating variant)
    final_line[16] = "n"   # AF
    final_line[17] = "n"   # SNP / snp_info  (LOAD-BEARING: col18 post-adjust)
    # Reference-row tail: "n" Reference column + sentinel 55 (DNA is REF, CFD is the ref
    # CFD, no separate ref recompute) + tmp_pos count. This is byte-identical to the
    # legacy non-IUPAC else-branch reference row, so every downstream consumer bins it
    # origin=ref.
    final_line.append("n")
    final_line.append(55)
    final_line.append(tmp_pos_mms)
    cluster_to_save.append(final_line)


# ---------------------------------------------------------------------------------
# 2.10.0: a SNP row's carrier whose haplotype also holds an indel inside the target
# ---------------------------------------------------------------------------------
# Verdicts on a carrier's haplotype, the values of observed_haplotypes.KEEP / DROP /
# PUTATIVE (repeated here so the dictionary path needs no observed_haplotypes).
_SLOT_KEEP, _SLOT_DROP, _SLOT_PUTATIVE = "KEEP", "DROP", "PUTATIVE"
# How far around a SNP target the store's indels are read: a haplotype is read around
# the target over its length and the bases its indels add or delete
# (indel_snp_cis.snp_target_frame); one that needs more cannot be read.
_SNP_INDEL_MARGIN = 500


def _merge_spans(spans, margin):
    """Sorted, disjoint (first, last) intervals covering every (lo, hi) of ``spans``
    widened by ``margin`` on each side (0-based, inclusive)."""
    out = []
    for lo, hi in sorted(spans):
        lo, hi = lo - margin, hi + margin
        if out and lo <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return [tuple(iv) for iv in out]


class _SnpRowIndels(object):
    """The indels of a phased indel genotype store (build_indel_genotypes: one line per
    indel alt, '<POS>_<REF>_<ALT>' then 'sample:gt,...') whose REF meets a SNP target
    span widened by ``margin``: only those a SNP row's carrier can hold inside, or
    around, its target. Their carriers are parsed when first asked for.

    ``store_path`` is the store's indel file; its MNV file (``mnv_path``; None: the one
    beside it, build_indel_genotypes.mnv_store_path) is read too where it is there (from
    2.10.1), its MNVs read as its indels are: an MNV inside a SNP row's target takes off the
    row a carrier whose haplotype holds it, its bases found nowhere on that haplotype
    (indel_snp_cis.snp_target_held). A store of 2.10.0 has no MNV file: no SNP row loses a
    carrier for an MNV, as in 2.10.0. An MNV file that cannot be read to its end (corrupt,
    cut short: build_indel_genotypes.read_mnv_lines) is read so too, the indel file as it is:
    ``mnv_error`` says why (None where it was read, or is not there), for the NOTE
    _read_snp_row_indels writes. An indel file that cannot be read raises, as before."""

    def __init__(self, store_path, spans, margin, mnv_path=None):
        self.intervals = _merge_spans(spans, margin)
        self._ivstarts = [a for a, _b in self.intervals]
        self.indels = []
        self._tokens = {}
        self._gts = {}
        if mnv_path is None:
            mnv_path = _big.mnv_store_path(store_path)
        self.mnv_path = mnv_path or None
        self.mnv_error = None
        if self.intervals:
            with (gzip.open(store_path, "rt") if store_path.endswith(".gz")
                  else open(store_path)) as fh:
                self._take(fh)
            if mnv_path and os.path.isfile(mnv_path):
                lines, self.mnv_error = _big.read_mnv_lines(mnv_path)
                self._take(lines or ())
        self.indels.sort()
        self._starts = [p for p, _r, _a in self.indels]
        self._maxref = max((len(r) for _p, r, _a in self.indels), default=1)

    def _take(self, lines):
        starts = self._ivstarts
        for line in lines:
            key, _tab, toks = line.partition("\t")
            pos, _u, rest = key.partition("_")
            ref, _u, alt = rest.partition("_")
            try:
                p0 = int(pos) - 1
            except ValueError:
                continue
            k = bisect.bisect_right(starts, p0 + len(ref) - 1) - 1
            if k < 0 or self.intervals[k][1] < p0:
                continue  # meets no target's surroundings
            # REF and ALT in upper case (build_indel_genotypes.store_key)
            rec = (p0 + 1, ref.upper(), alt.upper())
            toks = toks.rstrip("\n")
            if rec in self._tokens:
                # an indel the VCF writes on two lines, in one case or in two:
                # one allele, its carriers merged
                # (build_indel_genotypes.merge_store_carriers)
                self._tokens[rec] = _big.merge_store_carriers(self._tokens[rec], toks)
                continue
            self.indels.append(rec)
            self._tokens[rec] = toks

    def __len__(self):
        return len(self.indels)

    def near(self, first, last):
        """The indels whose REF meets the reference positions first..last."""
        k = bisect.bisect_left(self._starts, first - self._maxref + 1)
        out = []
        while k < len(self.indels) and self.indels[k][0] - 1 <= last:
            p, r, _a = self.indels[k]
            if p - 1 + len(r) > first:
                out.append(self.indels[k])
            k += 1
        return out

    def touching(self, lo, hi):
        """The indels that change the reference bases lo..hi of a haplotype carrying
        them (indel_snp_cis.changes_span): a deleted or replaced base inside, or bases
        inserted between two of them. One whose deleted bases all lie outside (its
        junction at or past the target's edge), or that inserts before the first base
        or after the last, leaves them as they are."""
        return [rec for rec in self.near(lo - 1, hi + 1)
                if _isc.changes_span(rec[0], rec[1], rec[2], lo, hi)]

    def covers(self, first, last):
        """True iff the reference positions first..last were read whole."""
        k = bisect.bisect_right(self._ivstarts, first) - 1
        return k >= 0 and self.intervals[k][1] >= last

    def carriers(self, rec):
        """{sample: normalized genotype} of an indel (build_indel_genotypes)."""
        gts = self._gts.get(rec)
        if gts is None:
            gts = {}
            for tok in self._tokens.get(rec, "").split(","):
                s, _c, g = tok.partition(":")
                if s:
                    gts[s] = g
            self._gts[rec] = gts
        return gts


def _snp_site(pos0):
    """{forward alt: {sample: genotype}} of the SNP records at ``pos0`` (0-based), each
    genotype read against its own alt (indel_snp_cis.biallelic_site): from the
    dictionary entries the run read, else the Tier-1 genotype store; {} at a position
    with none; None where neither can say (a dictionary key the run did not read, and no
    Tier-1 store)."""
    if pos0 in _snp_site_cache:
        return _snp_site_cache[pos0]
    raw = {}
    if _dict_keys_read is not None and (current_chr + "," + str(pos0 + 1)) in _dict_keys_read:
        snps, samples, _rs, _af, _info = retrieveFromDict(pos0)
        for alt, toks in zip(snps, samples):
            if toks and len(alt) == 1:
                raw[alt] = dict(t.split(":", 1) for t in toks if ":" in t)
    elif mygt is not None:
        for alt in mygt.alts_at(pos0 + 1):
            if len(alt) == 1 and alt in "ACGT":
                raw[alt] = dict(t.partition(":")[::2]
                                for t in (mygt.carrier_tokens(pos0 + 1, alt) or []))
    else:
        raw = None
    rec = None if raw is None else _isc.biallelic_site(raw)
    if len(_snp_site_cache) > 200000:
        _snp_site_cache.clear()
    _snp_site_cache[pos0] = rec
    return rec


def _snp_slot_allele(sample, slot, lo, hi, row):
    """source -> base on the haplotype of ``sample`` on ``slot`` (None: a candidate
    haplotype of an unphased sample) that holds a SNP row's alleles ``row`` ({0-based
    position: alt}) in its target lo..hi: an ALT base is itself; a position of the target
    holds the row's allele; one outside it the haplotype's own SNP allele, else the
    reference base. None where the genotypes cannot put an allele on the haplotype (an
    unphased or missing call, two alts on one slot, a position no source read)."""
    def allele(src):
        if isinstance(src, str):
            return src
        if not 0 <= src < len(genomeStr):
            return None
        if lo <= src <= hi:
            return row.get(src, genomeStr[src])
        rec = _snp_site(src)
        if rec is None:
            return None
        got = None
        for alt, carriers in rec.items():
            g = carriers.get(sample)
            if g is None:
                continue
            toks, kind = _isc._gt_tokens(g)
            if all(t == "1" for t in toks):
                t = "1"  # homozygous (or haploid): the alt is on every slot
            elif slot is not None and kind == "phased" and slot < len(toks):
                t = toks[slot]
            else:
                return None
            if t == "1":
                if got is not None:
                    return None
                got = alt
            elif t != "0":
                return None
        return got or genomeStr[src]
    return allele


def _snp_indel_on_slot(sample, slot, rec):
    """True / False: whether the haplotype of ``sample`` on ``slot`` holds the store's
    indel ``rec``; None where its genotype cannot put it on that haplotype (an unphased
    heterozygous call, or a candidate haplotype of an unphased sample). A homozygous (or
    haploid) carrier holds it on every haplotype."""
    g = _snp_indels.carriers(rec).get(sample)
    if g is None:
        return False
    toks, kind = _isc._gt_tokens(g)
    if all(t == "1" for t in toks):
        return True
    if slot is not None and kind == "phased" and slot < len(toks):
        return toks[slot] == "1"
    return None if "1" in toks else False


def _snp_slot_verdict(sample, slot, vset, lo, hi, touching, readings=None):
    """KEEP, DROP or PUTATIVE: whether the haplotype of ``sample`` on ``slot`` (None: a
    candidate haplotype of an unphased sample) holding the SNP alts ``vset`` ({(column,
    alt)}, the column counted from lo) has the SNP row's target lo..hi, given the
    store's indels that change its bases (``touching``).

    It does when it holds none of them (KEEP). One it holds changes the target, unless
    its own bases still read the target at its place, from the first base on or up to
    the last, through the row's SNPs (a repeat unit gained or lost at the target's edge:
    indel_snp_cis.snp_target_held), read with every indel of the store it holds there:
    KEEP if they do, DROP if not, or if they cannot be read: a way that reaches a base of
    a variant the slot cannot be written with (an indel there whose slot is unknown, two
    records of one base, a SNP alt on an indel's REF), or a frame the store was not read
    over. One past the bases a way compares, or before them, does not stop it (since
    2.10.0's release gates, as on an indel row: up to them, any such indel of the frame
    on a way's side stopped it). An indel
    whose slot is unknown (an unphased heterozygous call, or an unphased sample's
    candidate haplotype) cannot be tied to the haplotype: if no other one is on it, the
    carrier stays, PUTATIVE. An indel at the position of a SNP the row names is another
    allele of that base (a haplotype holding both is one VCF record), so a slot phased
    with both is a phasing artefact: it takes no carrier off the row, as for an indel
    row's own position (2.8.1). An MNV there is not: it replaces that base and as many
    after it, so a slot holding both is read base by base, the row's SNP against the
    MNV's own base (2.10.1; indel_snp_cis.allele_breaks_record, which keeps a true
    third-base conflict an artefact).

    ``readings`` (a dict of the target's, or None) keeps each reading of the bases: it
    depends on the haplotype only through the indels each way reads, those it reaches
    whose slot is unknown, the row's SNPs and the haplotype's alleles at the frame's
    positions outside the target that hold a SNP record, so the carriers of one common
    indel share a reading."""
    row = {lo + pc: alt for pc, alt in vset}
    mine, unknown = [], False
    for rec in touching:
        if rec[0] - 1 in row and len(rec[1]) != len(rec[2]):
            continue  # another allele of a row SNP's base: a phasing artefact
        on = _snp_indel_on_slot(sample, slot, rec)
        if on is None:
            unknown = True
        elif on:
            mine.append(rec)
    if not mine:
        return _SLOT_PUTATIVE if unknown else _SLOT_KEEP
    first, last = _isc.snp_target_frame(lo, hi, mine)
    held = [list(mine), list(mine)]  # the indels each way reads
    unread = [[], []]                # those it reaches whose slot is unknown
    for rec in _snp_indels.near(first, last):
        p, r, a = rec
        if rec in mine or (p - 1 in row and len(r) != len(a)):
            continue
        reach = (p - 2 + len(r) >= lo, p - 1 <= hi)  # from the first base on, up to the last
        if not any(reach):
            continue
        on = _snp_indel_on_slot(sample, slot, rec)
        if on is False:
            continue
        for side in (0, 1):
            if reach[side]:
                (unread[side] if on is None else held[side]).append(rec)
    for side in (0, 1):
        if not _snp_indels.covers(*_isc.snp_target_frame(lo, hi, held[side])):
            held[side] = None  # the store was not read that far
    allele = _snp_slot_allele(sample, slot, lo, hi, row)
    frames = [_isc.snp_target_frame(lo, hi, h) for h in held if h is not None]
    if readings is None or not frames:
        held_bases = _isc.snp_target_held(lo, hi, sorted(row), held, allele, genomeStr,
                                          unread)
    else:
        first, last = min(f[0] for f in frames), max(f[1] for f in frames)
        sites = readings.get((first, last))
        if sites is None:  # the positions where one haplotype's allele can differ
            sites = readings[(first, last)] = [
                q for q in range(max(first, 0), min(last + 1, len(genomeStr)))
                if not lo <= q <= hi and _snp_site(q)]
        key = (tuple(None if h is None else tuple(h) for h in held),
               tuple(tuple(u) for u in unread), vset, tuple(allele(q) for q in sites))
        held_bases = readings.get(key)
        if held_bases is None:
            held_bases = readings[key] = _isc.snp_target_held(lo, hi, sorted(row), held,
                                                              allele, genomeStr, unread)
    if held_bases:
        _snp_indel_stats["kept"] += 1
        return _SLOT_KEEP
    return _SLOT_DROP


def _snp_row_slot_filter(split):
    """The slot filter (observed_haplotypes.enumerate_observed_haplotypes) of the SNP
    target ``split`` in a per-sample search: _snp_slot_verdict for each haplotype a
    carrier contributes, the dropped ones recorded in its ``dropped`` set of (sample,
    variant set). None when no indel of the store changes the target's bases (or no
    store was read): then every carrier stays, and the rows are those of 2.8.1."""
    if _snp_indels is None or _isc is None or _FAST_MODE:
        return None
    lo, hi = _isc.snp_target_span(int(split[4]), len(split[2].replace("-", "")))
    touching = _snp_indels.touching(lo, hi)
    if not touching:
        return None
    holders = set().union(*(_snp_indels.carriers(rec) for rec in touching))
    seen = {}
    readings = {}
    dropped = set()

    def verdict(sample, slot, vset):
        if sample not in holders:
            return _SLOT_KEEP  # holds none of the indels that change the target
        key = (sample, slot, vset)
        v = seen.get(key)
        if v is None:
            v = seen[key] = _snp_slot_verdict(sample, slot, vset, lo, hi, touching,
                                              readings)
            if v == _SLOT_DROP:
                dropped.add((sample, vset))
            elif v == _SLOT_PUTATIVE:
                _snp_indel_stats["putative"] += 1
        return v
    verdict.dropped = dropped
    return verdict


def _filter_snp_lattice(levels, slot, unphased, verdict, kept):
    """Take off each SNP combination of a dictionary-path lattice (``levels``: {level:
    {key: [sequence, carriers, info]}}, the carriers of haplotype slot ``slot``, None on
    an unphased dataset) the carriers whose haplotype does not have its target
    (``verdict``: _snp_row_slot_filter); a carrier with an unphased SNP call in the
    window (``unphased``) is asked as an unphased sample's candidate. A combination's
    key alternates (column, alt). ``kept`` ({variant set: carriers}) is filled in with
    the carriers each combination keeps. Untouched carriers keep their set as it was."""
    for level in levels:
        for key, ent in levels[level].items():
            vset = frozenset(zip(key[0::2], key[1::2]))
            if ent[1]:
                gone = {s for s in ent[1]
                        if verdict(s, None if s in unphased else slot, vset) == _SLOT_DROP}
                if gone:
                    ent[1] = ent[1] - gone
            kept.setdefault(vset, set()).update(ent[1])


def _count_snp_row_drops(verdict, kept_sets):
    """Add a target's dropped carrier listings to the stats: the (sample, variant set)
    pairs its slot filter dropped whose sample is not on that set's row after all
    (another of its haplotypes has it), and the sets left with no carrier. ``kept_sets``:
    {variant set: its carriers} as emitted."""
    if verdict is None or not verdict.dropped:
        return
    lost = [(s, v) for s, v in verdict.dropped if s not in kept_sets.get(v, ())]
    if lost:
        _snp_indel_stats["targets"] += 1
        _snp_indel_stats["listings"] += len(lost)
        _snp_indel_stats["gone"] += len({v for _s, v in lost if not kept_sets.get(v)})


def _iupac_decomposition_observed(split, guide_no_pam, cluster_to_save):
    """DICT-LESS observed-haplotype branch of iupac_decomposition.

    GATED by the caller on ``mygt is not None`` (a true dict-less install with a
    Tier-1 genotype store). Reads the window's genotypes ONCE, enumerates the DISTINCT
    haplotypes real individuals carry (via ``observed_haplotypes``), and feeds each
    into the shared finalization. Replaces the legacy per-SNP seed split, the 2^k
    growth lattice, the deferred phased peel AND the greedy IUPAC cap -- none of which
    run on this path. Cross-individual chimeras are excluded by construction; the
    IUPAC_CAP / high_variant_density BED are UNNECESSARY here (output is bounded by
    the number of distinct observed sets, not 2^k) and stay live only on the legacy
    path.
    """
    realTarget = split[2]
    replaceTarget = split[2].replace("-", "")
    refSeq = genomeStr[int(split[4]): int(split[4]) + len(replaceTarget)].upper()
    revert = False
    if split[6] == "-":
        revert = True
        replaceTarget = reverse_complement_table(replaceTarget)

    parse_haplotypes = _popsum.parse_haplotypes
    ploidy_of = _t0c.ploidy_of_for_chrom(current_chr)

    # 1) Collect the k ambiguity/variant columns, EXACTLY as the legacy loop gathers
    #    them (same boundary guard, same retrieveFromDict 5-tuple), but WITHOUT the
    #    per-SNP seed split. Each column carries per-alt carrier GT maps (from the
    #    genotype tier via retrieveFromDict's dict-less 5-tuple), the resolved per-alt
    #    alt-index (multiallelic-safe), and per-alt [rsID, AF, snp_info].
    positions = []
    for pos_c, c in enumerate(replaceTarget):
        if c not in iupac_code:
            continue
        if pos_c >= len(refSeq):
            # boundary guard: an IUPAC position past the (truncated) refSeq end would
            # index out of range -- skip it, exactly like the legacy path.
            continue
        snpToReplace, sampleSet, rsID, AF_var, snpInfo = retrieveFromDict(
            pos_c + int(split[4])
        )
        # Every alt of the position, its carriers' genotypes read against its own
        # allele index (a record listing several ALTs on one VCF line keeps its raw
        # 1|2 under each; a Tier-1 store compiled by this release holds them read so
        # already): "1" holds the alt.
        gt_maps = []
        for i, elem in enumerate(snpToReplace):
            # tokens are "sampleID:gt"; split each on its FIRST ':' (never on '|').
            gt_map = {}
            for tok in sampleSet[i]:
                if ":" in tok:
                    sid, gt = tok.split(":", 1)
                else:
                    sid, gt = tok, ""
                gt_map[sid.strip()] = gt.strip()
            gt_maps.append((elem, gt_map))
        gt_maps = _site.per_alt_entries(gt_maps)
        # #139: only the alts the target's own column stands for (_column_alleles).
        _admitted = _column_alleles(c, refSeq[pos_c], snpToReplace, pos_c + int(split[4]))
        alts, carrier_gts, alt_index, info, ps = [], [], [], [], None
        for i, elem in enumerate(snpToReplace):
            if elem not in _admitted:
                continue
            alts.append(elem)
            carrier_gts.append(gt_maps[i][1])
            alt_index.append("1")
            info.append([rsID[i], AF_var[i], snpInfo[i]])
        positions.append({
            "pos_c": pos_c,
            "alts": alts,
            "carrier_gts": carrier_gts,
            "alt_index": alt_index,
            "info": info,
            "ps": ps,  # PS not stored on-disk yet -> single-block assumption
        })

    if not positions:
        return

    # --- 2.5.1 FAST MODE: worst-POSSIBLE representative, NO haplotype enumeration ------
    # Emit the candidate's reference off-target (locus coverage) + ONE greedy worst-case
    # variant haplotype (the min-mismatch / max-CFD representative -- twopass_emit, brute-
    # force verified == argmin edit over all 2^k combinations), then RETURN without
    # enumerating the observed per-sample haplotypes. This is the enumeration-free
    # replacement for the intractable dense-panel post-analysis (49h+); the per-sample
    # phased resolution is traded for tractability (the rep is tagged PUTATIVE, its
    # carriers the union of the chosen alts' carriers). GATED on _FAST_MODE (opt-in via
    # CRISPRME_FAST_MODE); the observed/legacy enumeration below is untouched when OFF.
    if _FAST_MODE:
        refSeq_final = reverse_complement_table(refSeq) if revert else refSeq
        refSeq_with_bulges = _ref_with_bulges(refSeq_final, realTarget, guide_no_pam)
        # reference off-target ONCE (LOCUS-COVERAGE FIX), identical to the non-fast path.
        _finalize_reference_entry(
            split, realTarget, refSeq_final, refSeq_with_bulges, guide_no_pam,
            revert, cluster_to_save,
        )
        # normalize the gathered variant columns -> twopass_emit's candidate schema, then
        # build the single greedy worst-case representative haplotype.
        _columns = [
            {"pos_c": _col["pos_c"],
             "candidates": [
                 {"alt": _col["alts"][_i],
                  "carriers": set(_col["carrier_gts"][_i].keys()),
                  "info": _col["info"][_i]}
                 for _i in range(len(_col["alts"]))]}
            for _col in positions
        ]
        # PAM-validity checker (mirrors _finalize_observed_entry's pam_ok gate) so the
        # greedy prefers PAM-creating/PAM-preserving alleles at PAM-region variant columns
        # -- WITHOUT it a PAM-region variant is chosen by lex order and ~half the time the
        # rep is PAM-invalid -> the off-target is dropped (verified: 141 missed on chr22).
        def _pam_valid_fast(_seq_list):
            _s = reverse_complement_table("".join(_seq_list)) if revert else "".join(_seq_list)
            _tl = list(_s)
            for _p, _c in enumerate(realTarget):
                if _c == "-":
                    _tl.insert(_p, "-")
            for _i, _ch in enumerate(_tl[pam_begin:pam_end]):
                if _ch.upper() not in iupac_code_set[pam[_i]]:
                    return False
            return True
        _rep = _twopass_emit.greedy_worst_case(
            _columns, refSeq, realTarget, guide_no_pam, revert,
            pos_beg, pos_end, reverse_complement_table, pam_valid_fn=_pam_valid_fast,
        )
        # --max-degeneracy: the fewest mismatches with a valid PAM within the budget
        _rep = _cut_to_degeneracy(
            _rep, _columns, refSeq, realTarget, refSeq_with_bulges, guide_no_pam, revert,
            lambda _s: (0 if _pam_valid_fast(_s) else 1,
                        _aligned_mm(_s, realTarget, guide_no_pam, revert)),
        )
        if _rep["info"]:  # >=1 alt lowered/held the alignment vs the reference
            _finalize_observed_entry(
                split, realTarget, refSeq_final, refSeq_with_bulges, guide_no_pam,
                revert, "".join(_rep["seq"]), sorted(_rep["carriers"]),
                _rep["info"], _obshap.PUTATIVE, cluster_to_save,
            )
        # WORST-CASE CFD representative. The min-mismatch rep above does NOT maximize CFD
        # (CFD is a position-WEIGHTED product -- a seed mismatch outweighs several distal
        # ones), so scoring only it UNDER-states the worst-case CFD. CFD factorizes per
        # position, so a greedy per-column argmax over the allele sets is EXACT. Emit that
        # rep too (do_scores regime only) so the downstream best-CFD selection reports the
        # true worst-possible CFD; deduped against the min-mismatch rep by sequence.
        # ``do_scores`` / mm_scores / pam_scores are runtime globals (set after the FASTA
        # opens); globals().get keeps this a safe no-op under the pure-function unit harness.
        if globals().get("do_scores") and globals().get("mm_scores") is not None:
            def _cfd_fast(_seq_list):
                _s = reverse_complement_table("".join(_seq_list)) if revert else "".join(_seq_list)
                _tl = list(_s)
                for _p, _c in enumerate(realTarget):
                    if _c == "-":
                        _tl.insert(_p, "-")
                _t = "".join(_tl).upper()
                # position-aware bulge scoring (2.8.0): the in-place display alignment is
                # (split[1] crRNA, _t concrete protospacer+PAM); the DNA/RNA-bulge handling
                # and the PAM-proximal penalty live in cfd_score_bulge_aware.
                if _cfd_bulge_aware is not None:
                    return _cfd_bulge_aware(split[1], _t, mm_scores, pam_scores,
                                            do_scores=do_scores)
                return _cfd_clean(split[1], _t[:-3], _t[-2:], (mm_scores, pam_scores))

            def _emittable_fast(_seq_list, _chosen):
                # the finalizer KEEPS a variant off-target only if it has >=1 carrier AND
                # is within the mismatch budget AND has a valid PAM. Restrict the max-CFD
                # search to such combos, else the argmax can be a carrier-less combo the
                # finalizer drops -> a weaker EMITTABLE combo (the true worst-possible
                # carried off-target) would be reported instead (verified: chr22 residual).
                if not any(_chosen[_pc]["carriers"] for _pc in _chosen):
                    return False
                _s = reverse_complement_table("".join(_seq_list)) if revert else "".join(_seq_list)
                _tl = list(_s)
                for _p, _c in enumerate(realTarget):
                    if _c == "-":
                        _tl.insert(_p, "-")
                # count EXACTLY as _finalize_observed_entry does: every window position
                # whose base differs from the guide, INCLUDING bulge ('-') positions (the
                # finalizer does NOT skip them); the shared `- int(split[8])` then nets to
                # the real mismatch budget. Skipping bulges here under-counts and lets an
                # over-budget rep look valid (the chr22 double-bulge residual).
                _mm = 0
                for _i, _ch in enumerate(_tl[pos_beg:pos_end]):
                    if _i < len(guide_no_pam) and _ch.upper() != guide_no_pam[_i]:
                        _mm += 1
                if _mm - int(split[8]) > allowed_mms:
                    return False
                for _i, _ch in enumerate(_tl[pam_begin:pam_end]):
                    if _ch.upper() not in iupac_code_set[pam[_i]]:
                        return False
                # --max-degeneracy: the strongest alignment within the budget
                if MAX_DEGENERACY >= 0 and _wd.degeneracy(
                        _tl, refSeq_with_bulges, guide_no_pam, pam, pos_beg, pos_end,
                        pam_begin, pam_end) > MAX_DEGENERACY:
                    return False
                return True
            _cfd_rep = _twopass_emit.greedy_max_score(
                _columns, refSeq, realTarget, guide_no_pam, revert,
                pos_beg, pos_end, reverse_complement_table, _cfd_fast,
                valid_fn=_emittable_fast,
            )
            # a window too dense for greedy_max_score's exact search: cut the greedy one
            _cfd_rep = _cut_to_degeneracy(
                _cfd_rep, _columns, refSeq, realTarget, refSeq_with_bulges, guide_no_pam,
                revert, lambda _s: (0 if _pam_valid_fast(_s) else 1, -_cfd_fast(_s)),
            )
            if _cfd_rep["info"] and _cfd_rep["seq"] != _rep["seq"]:
                _finalize_observed_entry(
                    split, realTarget, refSeq_final, refSeq_with_bulges, guide_no_pam,
                    revert, "".join(_cfd_rep["seq"]), sorted(_cfd_rep["carriers"]),
                    _cfd_rep["info"], _obshap.PUTATIVE, cluster_to_save,
                )
        # (a dense window is listed in the high-variant-density BED by the main loop,
        # _record_dense_window, a greedy worst case standing for every window here)
        return
    # --- end fast mode ----------------------------------------------------------------

    # 2) Enumerate the distinct observed haplotypes (bounded by ~ploidy*n_carriers).
    #    NOTE: this may be EMPTY (a candidate whose registry variants are absent /
    #    unproductive in every individual). We must NOT early-return on an empty
    #    ``haplotypes`` -- the candidate's REFERENCE off-target is emitted below
    #    REGARDLESS, so its locus is never dropped (LOCUS-COVERAGE FIX; matches the
    #    legacy embedded-refSeq/sentinel-33 representation, which is present on every
    #    IUPAC candidate). The ``enumerate_observed_haplotypes`` contract never yields
    #    the empty/reference haplotype, so the reference row is our responsibility here.
    #    Past _MAX_UNIONS unions, a PUTATIVE sample's one union takes, at a column where it
    #    carries two or three alts, the one nearest the guide: one the PAM allows, then the
    #    one with the fewest mismatches, on a tie the smaller. A carrier's haplotype that
    #    also holds an indel changing the target's bases does not have this sequence: the
    #    slot filter takes it out (2.10.0; None, the 2.8.1 enumeration, when no indel of
    #    the phased store changes the target).
    _misses_alone = {}

    def _nearest(pos_c, alts):
        for alt in alts:
            if (pos_c, alt) not in _misses_alone:
                seq = list(refSeq)
                seq[pos_c] = alt
                _misses_alone[(pos_c, alt)] = (
                    _aligned_pam_misses(seq, realTarget, revert),
                    _aligned_mm(seq, realTarget, guide_no_pam, revert))
        return min(alts, key=lambda alt: (_misses_alone[(pos_c, alt)], alt))

    slot_filter = _snp_row_slot_filter(split)
    haplotypes = _obshap.enumerate_observed_haplotypes(
        positions, refSeq, parse_haplotypes, ploidy_of, current_chr,
        max_putative=IUPAC_CAP, max_unions=_MAX_UNIONS, choose=_nearest,
        slot_filter=slot_filter,
    )
    _count_snp_row_drops(slot_filter, {h.variant_set: h.carriers for h in haplotypes})

    # 3) Build the reference-with-bulges row ONCE (mirrors the legacy block).
    refSeq_final = reverse_complement_table(refSeq) if revert else refSeq
    refSeq_with_bulges = _ref_with_bulges(refSeq_final, realTarget, guide_no_pam)

    # 3a) Emit the candidate's REFERENCE off-target ONCE (LOCUS-COVERAGE FIX; on the plus
    #     strand: see the helper). This is
    #     emitted whether or not any observed variant haplotype survived, mirroring the
    #     legacy path (which always represents the reference via its alt rows' embedded
    #     refSeq). It is a pure reference alignment (no alt), origin=ref, in-budget/PAM
    #     gated exactly like the finalizer -- so the observed path's LOCUS coverage
    #     matches stable while still collapsing phantom multi-variant combinations.
    _finalize_reference_entry(
        split, realTarget, refSeq_final, refSeq_with_bulges, guide_no_pam,
        revert, cluster_to_save,
    )

    # SAFETY VALVE (visibility, not truncation): a dense/hypervariable window (many
    # ambiguity columns) still emits every REAL observed haplotype below -- sensitivity-
    # first, never miss a putative region -- and we LOG it to the shared high-variant-
    # density BED (as the legacy cap does) so an MHC-scale window is surfaced. Unlike the
    # legacy 2^k cap this is O(#distinct observed sets), so no truncation is needed. It
    # unions hap.carriers, so it is a natural no-op when ``haplotypes`` is empty.
    #
    # PER-SAMPLE CONTRACT (2.7.10): we DO NOT emit a synthetic cross-sample worst-case
    # representative here. The legacy "surface the worst case" greedy rep picked the
    # min-mismatch allele PER COLUMN independently and unioned carriers across DIFFERENT
    # samples -- a chimera NO single individual carries, which (being highest-CFD) then
    # won the per-cluster representative and over-stated both the risk and the carrier
    # roster (e.g. a 15-SNP, 47-"carrier" CFD-0.57 row at chr14:106770868 that nobody
    # actually carries, while the real observed haplotypes are <=2 variants, CFD ~0). In
    # --per-sample mode an off-target is reported ONLY if >=1 real individual carries it;
    # every such haplotype is emitted by the observed loop below, and the reference off-
    # target (locus coverage) above plus this BED line keep the dense region visible
    # without fabricating a carrier-less worst case. The conservative worst-case rep
    # remains the correct behavior for POPULATION-LEVEL mode (the _FAST_MODE early-return
    # path above), which is unchanged.
    #
    # So no greedy worst case stands for the window, over the cap or hyperdense within it.
    # (The main loop lists such a window in the high-variant-density BED,
    # _record_dense_window, with the samples carrying an ALT there: those of these
    # haplotypes, and those whose haplotype an indel took off the window's rows.)

    # 3b) Finalize each observed VARIANT haplotype through the shared finalizer (may be
    #     an empty loop when no productive observed haplotype exists).
    for hap in haplotypes:
        _finalize_observed_entry(
            split, realTarget, refSeq_final, refSeq_with_bulges, guide_no_pam,
            revert, hap.seq, sorted(hap.carriers), hap.info, hap.phase_state,
            cluster_to_save, getattr(hap, "carrier_slots", None),
        )


def iupac_decomposition(split, guide_no_bulge, guide_no_pam, cluster_to_save):
    # DICT-LESS observed-haplotype path: GATED on a Tier-1 genotype store being
    # present (mygt) AND the enumerator + its parsing helpers being importable. When
    # ANY is absent (every dict-based install, and any old deploy) fall through to the
    # BYTE-IDENTICAL legacy path below (per-SNP seed split + 2^k lattice + deferred
    # peel + greedy cap). This is the ONLY behavioral fork; nothing below changes.
    if mygt is not None and _obshap is not None and _popsum is not None \
            and _t0c is not None:
        _iupac_decomposition_observed(split, guide_no_pam, cluster_to_save)
        return
    # A per-sample window denser than CRISPRME_IUPAC_CAP on the classic dictionaries (an
    # index without the dict-less tiers): up to 2.8.1 its greedy worst-case alignment, whose
    # carriers were those of any allele it took, so that nobody need carry it (5 rows of
    # the README guide on the self-test's NGG_2_hg38_chr22+hg38_1000G named 102 individuals
    # 114 times). The dictionary holds the same genotypes the tiers do: enumerate the
    # haplotypes the window's carriers have, as the tiers' path does.
    if not _FAST_MODE and not registry_only_mode and IUPAC_CAP >= 0 and _obshap is not None \
            and _popsum is not None and _t0c is not None:
        # the sequences the window spells, counted as the code below counts them for its
        # cap (window_density: in bits, a three-allele column log2 3, a Q 2)
        if _wd.over_cap(_wd.sequences(split[2].replace("-", "")), IUPAC_CAP):
            _iupac_decomposition_observed(split, guide_no_pam, cluster_to_save)
            return

    realTarget = split[2]
    replaceTarget = split[2].replace("-", "")
    refSeq = genomeStr[int(split[4]) : int(split[4]) + len(replaceTarget)].upper()

    revert = False
    if split[6] == "-":
        revert = True
        replaceTarget = reverse_complement_table(replaceTarget)

    # dict with IUPAC scompositions
    totalDict = dict()
    totalDict[0] = dict()
    totalDict[0][0] = dict()
    if haplotype_check:
        totalDict[1] = dict()
        totalDict[1][0] = dict()
    # 2.10.0 (per-sample): the carriers whose haplotype also holds an indel that changes
    # the target leave its rows (None: no indel of the phased store changes it, or a
    # population-level search: the 2.8.1 rows). snp_unphased: the carriers with an
    # unphased SNP call in this window, whose slot is unknown.
    snp_filter = _snp_row_slot_filter(split)
    snp_unphased = set()
    countIUPAC = 0
    for pos_c, c in enumerate(replaceTarget):
        if c in iupac_code:
            if pos_c >= len(refSeq):
                # refSeq is genomeStr[pos : pos+len(replaceTarget)]; near a chromosome
                # boundary (or from an out-of-range position on the variant-enriched
                # combined index) it comes back truncated, shorter than replaceTarget.
                # An IUPAC position past its end would then hit listReplaceTarget[pos_c]
                # / refSeq[pos_c] / greedy_seq[pos_c] with an out-of-range index
                # (IndexError, aborting the whole post-analysis). Skip such positions.
                continue
            countIUPAC += 1
            snpToReplace, sampleSet, rsID, AF_var, snpInfo = retrieveFromDict(
                pos_c + int(split[4])
            )
            # #139, as the observed path: only the alts the target's own column stands
            # for, so the two paths agree (the dictionary lists the alts the enrichment
            # coded at the position, and one the column does not hold is no allele of
            # this off-target). Not on a sites-only registry: it lists every record of
            # its VCF, the earlier records of a split site that an index built by
            # CRISPRitz 2.9.1 or earlier never coded and non-PASS records included, each
            # the panel's own allele at its own position, and this path substitutes
            # every one, as up to 2.8.1 (the finalizer's budget and PAM gates decide the
            # row). Filtered, a search of the published mega index lost them: on chr22,
            # for five guides, the highest CFD of 114 sites fell (TRAC's
            # chr22:22,900,049 from 0.524 to 0.127).
            if _sites_only_registry:
                _admitted = set(snpToReplace)
            else:
                _admitted = _column_alleles(c, refSeq[pos_c], snpToReplace,
                                            pos_c + int(split[4]))
            for i, elem in enumerate(snpToReplace):
                if elem not in _admitted:
                    continue
                listReplaceTarget = list(refSeq)
                listReplaceTarget[pos_c] = elem
                listInfo = [[rsID[i], AF_var[i], snpInfo[i]]]
                if haplotype_check:
                    haploSamples = {0: [], 1: []}
                    for count, sample in enumerate(sampleSet[i]):
                        sampleInfo = sample.split(":")
                        gt_alleles = sampleInfo[1].split("|")
                        if snp_filter is not None and len(gt_alleles) < 2:
                            snp_unphased.add(sampleInfo[0])  # its slot is unknown
                        for haplo in totalDict:
                            allele = gt_alleles[haplo] if len(gt_alleles) > haplo else gt_alleles[0]  # haploid guard
                            # a missing allele ('.') carries nothing (METHODS section 4), as
                            # the Tier-1 path reads it: up to 2.10.0 a '.|1' carrier was put
                            # on both slots, and listed on the other slot's target too
                            if allele not in ("0", "."):
                                haploSamples[haplo].append(sampleInfo[0])
                    totalDict[0][0][(pos_c, elem)] = [
                        listReplaceTarget,
                        set(haploSamples[0]),
                        listInfo,
                    ]
                    totalDict[1][0][(pos_c, elem)] = [
                        listReplaceTarget,
                        set(haploSamples[1]),
                        listInfo,
                    ]
                else:
                    sampleList = list()
                    for count, sample in enumerate(sampleSet[i]):
                        sampleList.append(sample.split(":")[0])
                    totalDict[0][0][(pos_c, elem)] = [
                        listReplaceTarget,
                        set(sampleList),
                        listInfo,
                    ]

    if countIUPAC > 0:  # if found valid alternative targets
        # High-variant-density cap: a window spelling more than 2^IUPAC_CAP sequences
        # (window_density.sequences) would have the multi-SNP combination below enumerate
        # as many. Instead report a single GREEDY representative per haplotype -- at each
        # ambiguity position pick the min-mismatch allele (preferring an alt on ties, which
        # keeps PAM-region variant alleles so PAM-creation is preserved). This is the
        # exact min-mismatch / max-CFD haplotype (mismatch is additive per position,
        # so the greedy equals the argmin over all 2^k combinations) without the
        # blow-up. The region is logged to <out>.high_variant_density_regions.bed.
        # FAST MODE forces the greedy representative for EVERY window (never enumerate the
        # 2^k lattice); otherwise it triggers only above the cap. The greedy rep is the
        # exact min-mismatch / max-CFD haplotype either way.
        _n_seq = _wd.sequences(replaceTarget)
        capped = _FAST_MODE or _wd.over_cap(_n_seq, IUPAC_CAP)
        # (Only GENUINELY-dense windows are listed in the BED, over the cap or hyperdense
        # whatever the cap is, by the main loop: _record_dense_window. In fast mode
        # ``capped`` is forced for every window, which the BED does not follow.)
        if capped:
            # PAM-validity of a candidate (mirrors the finalizer's pam_ok gate); consumed
            # by the fast-mode greedy so a PAM-region variant is not decided by lex order
            # (which drops ~half the PAM-creation off-targets).
            def _pam_ok_leg(seq_list):
                _s = reverse_complement_table("".join(seq_list)) if revert else "".join(seq_list)
                _tl = list(_s)
                for _p, _c in enumerate(realTarget):
                    if _c == "-":
                        _tl.insert(_p, "-")
                for _i, _ch in enumerate(_tl[pam_begin:pam_end]):
                    if _ch.upper() not in iupac_code_set[pam[_i]]:
                        return False
                return True

            # --max-degeneracy counts the ambiguous columns of an alignment against its
            # aligned reference, which the finalization below builds the same way
            _ref_aln = (
                _ref_with_bulges(reverse_complement_table(refSeq) if revert else refSeq,
                                 realTarget, guide_no_pam)
                if MAX_DEGENERACY >= 0 else None
            )

            # Build the greedy representative per haplotype and REPLACE the per-SNP
            # level-0 entries with that single entry, so the finalization below scores
            # exactly one row (bulges/PAM/creation/CFD via the existing code path).
            for count in totalDict:
                # group candidate alt alleles by ambiguity position
                by_pos = {}
                for (pos_c, elem), v in totalDict[count][0].items():
                    by_pos.setdefault(pos_c, []).append((elem, v))
                # the window's variant columns as twopass_emit takes them. v[1] is the
                # carrier set; v[2] a one-element [[rsID, AF, snp]] list (per-SNP level-0
                # entry).
                _cols = [
                    {"pos_c": _pc,
                     "candidates": [{"alt": _elem, "carriers": _v[1], "info": _v[2][0]}
                                    for _elem, _v in _cands]}
                    for _pc, _cands in by_pos.items()
                ]
                if _FAST_MODE and _twopass_emit is not None:
                    # FAST MODE: the PAM-aware, multi-pass + brute-force greedy
                    # (twopass_emit.greedy_worst_case) -- lossless, prefers PAM-creating
                    # alleles so a PAM-region variant off-target is not silently dropped
                    # (the real-data 141-miss fix).
                    _rep = _twopass_emit.greedy_worst_case(
                        _cols, refSeq, realTarget, guide_no_pam, revert,
                        pos_beg, pos_end, reverse_complement_table, pam_valid_fn=_pam_ok_leg)
                    greedy_seq = _rep["seq"]
                    greedy_samples = set(_rep["carriers"])
                    greedy_info = list(_rep["info"])
                else:
                    # DEFAULT (dense >IUPAC_CAP window): the legacy min-mismatch greedy,
                    # BYTE-IDENTICAL to the shipped behavior -- strict improvement, or a
                    # mismatch-neutral tie preferring an alt (lexicographically-smaller;
                    # #139). No PAM awareness here (the dense-window rep is an approximation
                    # already flagged in the high-variant-density BED).
                    greedy_seq = list(refSeq)  # pre-revert reference
                    greedy_samples, greedy_info = set(), []
                    for pos_c, cands in by_pos.items():
                        ref_allele = refSeq[pos_c]
                        ref_mm = _aligned_mm(greedy_seq, realTarget, guide_no_pam, revert)
                        best_elem, best_mm, best_v = ref_allele, ref_mm, None
                        for elem, v in cands:
                            trial = list(greedy_seq)
                            trial[pos_c] = elem
                            m = _aligned_mm(trial, realTarget, guide_no_pam, revert)
                            if m < best_mm or (
                                m == best_mm and (best_v is None or elem < best_elem)
                            ):
                                best_mm, best_elem, best_v = m, elem, v
                        if best_v is not None:
                            greedy_seq[pos_c] = best_elem
                            greedy_samples |= best_v[1]
                            greedy_info.extend(best_v[2])
                    _rep = {"seq": greedy_seq, "carriers": greedy_samples,
                            "info": greedy_info,
                            "chosen": {_col["pos_c"]: next(
                                (_c for _c in _col["candidates"]
                                 if greedy_seq[_col["pos_c"]] != refSeq[_col["pos_c"]]
                                 and _c["alt"] == greedy_seq[_col["pos_c"]]), None)
                                for _col in _cols}}
                # --max-degeneracy: the fewest mismatches with a valid PAM within it
                _cut = _cut_to_degeneracy(
                    _rep, _cols, refSeq, realTarget, _ref_aln, guide_no_pam, revert,
                    lambda _s: (0 if _pam_ok_leg(_s) else 1,
                                _aligned_mm(_s, realTarget, guide_no_pam, revert)),
                )
                if _cut is not _rep:
                    greedy_seq = list(_cut["seq"])
                    greedy_samples = set(_cut["carriers"])
                    greedy_info = list(_cut["info"])
                if not greedy_info:  # no allele changed anything: document the region anyway
                    any_v = next(iter(totalDict[count][0].values()), None)
                    if any_v is not None:
                        greedy_info = list(any_v[2])
                        greedy_samples = set(any_v[1])
                # No column of the window admitted an alt (each code a neighbouring
                # position's, #139): no variant row, as without the cap. On a
                # registry-only install, where a row needs no carrier, an entry naming no
                # variant stopped the post-analysis (IndexError below).
                totalDict[count][0] = (
                    {("greedy", 0): [greedy_seq, greedy_samples, greedy_info]}
                    if greedy_info else {}
                )
                # WORST-CASE CFD representative (mirrors the observed fast path,
                # new_simple_analysis.py:700). The min-mismatch greedy above does NOT
                # maximize CFD (CFD is a position-WEIGHTED product -- a seed mismatch
                # outweighs several distal ones), so scoring only it UNDER-states the
                # worst-case CFD on THIS dict/registry (mega) path too. CFD factorizes
                # per position, so the per-column argmax is EXACT (bounded brute-force
                # fallback covers the JOINT-PAM factor). Emit it as a SECOND level-0
                # entry: ``capped`` skips the lattice growth (range(0)) AND the peel
                # (`not capped`), so two level-0 entries are finalized INDEPENDENTLY
                # (never crossed), and the downstream best-CFD selection then reports the
                # true worst-possible CFD. GATED on _FAST_MODE + do_scores so the dense-
                # cap (non-fast IUPAC_CAP) path stays BYTE-IDENTICAL. The finalizer's own
                # carrier/budget/PAM gates (lines ~1167/1215/1217) drop a non-emittable
                # rep -- so we constrain the argmax to EMITTABLE combos (``valid_fn``),
                # else the argmax could be a dropped combo and a WEAKER emittable rep
                # would win (the observed-path residual). ``_cols`` is the fast branch's
                # per-position candidate schema (defined above under the same _FAST_MODE
                # guard); ``registry_only_mode`` tolerates the empty carrier set the
                # sites-only mega index produces (matches the finalizer's line-1167 gate).
                if (
                    _FAST_MODE
                    and _twopass_emit is not None
                    and globals().get("do_scores")
                    and globals().get("mm_scores") is not None
                ):
                    def _cfd_fast_leg(_seq_list):
                        _s = (
                            reverse_complement_table("".join(_seq_list))
                            if revert
                            else "".join(_seq_list)
                        )
                        _tl = list(_s)
                        for _p, _c in enumerate(realTarget):
                            if _c == "-":
                                _tl.insert(_p, "-")
                        _t = "".join(_tl).upper()
                        # position-aware bulge scoring (2.8.0) -- see _cfd_fast above.
                        if _cfd_bulge_aware is not None:
                            return _cfd_bulge_aware(split[1], _t, mm_scores, pam_scores,
                                                    do_scores=do_scores)
                        return _cfd_clean(split[1], _t[:-3], _t[-2:], (mm_scores, pam_scores))

                    def _emittable_leg(_seq_list, _chosen):
                        # KEEP only what the finalizer keeps: >=1 carrier (unless
                        # registry-only) AND within the mismatch budget (count bulges
                        # exactly as the finalizer does, then subtract split[8]) AND a
                        # valid PAM.
                        if not registry_only_mode and not any(
                            _chosen[_pc]["carriers"] for _pc in _chosen
                        ):
                            return False
                        _s = (
                            reverse_complement_table("".join(_seq_list))
                            if revert
                            else "".join(_seq_list)
                        )
                        _tl = list(_s)
                        for _p, _c in enumerate(realTarget):
                            if _c == "-":
                                _tl.insert(_p, "-")
                        _mm = 0
                        for _i, _ch in enumerate(_tl[pos_beg:pos_end]):
                            if _i < len(guide_no_pam) and _ch.upper() != guide_no_pam[_i]:
                                _mm += 1
                        if _mm - int(split[8]) > allowed_mms:
                            return False
                        for _i, _ch in enumerate(_tl[pam_begin:pam_end]):
                            if _ch.upper() not in iupac_code_set[pam[_i]]:
                                return False
                        # --max-degeneracy: the strongest alignment within the budget
                        if MAX_DEGENERACY >= 0 and _wd.degeneracy(
                                _tl, _ref_aln, guide_no_pam, pam, pos_beg, pos_end,
                                pam_begin, pam_end) > MAX_DEGENERACY:
                            return False
                        return True

                    _cfd_rep = _twopass_emit.greedy_max_score(
                        _cols, refSeq, realTarget, guide_no_pam, revert,
                        pos_beg, pos_end, reverse_complement_table, _cfd_fast_leg,
                        valid_fn=_emittable_leg,
                    )
                    # a window too dense for greedy_max_score's exact search: cut the
                    # greedy one
                    _cfd_rep = _cut_to_degeneracy(
                        _cfd_rep, _cols, refSeq, realTarget, _ref_aln, guide_no_pam, revert,
                        lambda _s: (0 if _pam_ok_leg(_s) else 1, -_cfd_fast_leg(_s)),
                    )
                    if _cfd_rep["info"] and list(_cfd_rep["seq"]) != list(greedy_seq):
                        totalDict[count][0][("greedy_cfd", 1)] = [
                            list(_cfd_rep["seq"]),
                            set(_cfd_rep["carriers"]),
                            list(_cfd_rep["info"]),
                        ]
                # 2.5.2 LOSSLESS-DENSE (registry-only / sites-only, e.g. the mega): with no
                # per-sample genotypes we cannot confirm cis, but the co-located variants
                # form a PUTATIVE maximal haplotype that the min-mismatch greedy drops. Emit
                # the full co-located union as an extra level-0 entry so a dense window's
                # multi-variant off-target is not MISSED. Carriers empty -> the finalizer
                # emits it with the "NA" Samples sentinel (registry_only_mode); its mm/PAM
                # budget gate drops the union if it is over budget or PAM-invalid (no phantom
                # rows). Scoped to registry-only: the genotyped dict-less path is already
                # lossless via the observed enumerator, and a per-sample union would risk
                # phantom (trans-as-cis) haplotypes. Default OFF -> byte-identical.
                if _LOSSLESS_DENSE and registry_only_mode:
                    # A haplotype holds one allele of a position: one union per choice of
                    # alt at the columns holding two or three (CRISPRitz 2.10.0 codes every
                    # ALT) while there are at most _MAX_UNIONS of them; past that, one
                    # union with the alt the greedy representative took at each such
                    # column (else the column's first).
                    _cols = sorted(by_pos)
                    _choices = [list(by_pos[_pc]) for _pc in _cols]
                    _n = 1
                    for _ch in _choices:
                        _n *= len(_ch)
                    if _n > _MAX_UNIONS:
                        for _k, _pc in enumerate(_cols):
                            if len(_choices[_k]) > 1:
                                _took = [_cv for _cv in _choices[_k]
                                         if _cv[0] == greedy_seq[_pc]]
                                _choices[_k] = _took or _choices[_k][:1]
                    for _u, _pick in enumerate(itertools.product(*_choices)):
                        _union_seq = list(refSeq)
                        _union_info = []
                        for _pc, (_elem, _v) in zip(_cols, _pick):
                            _union_seq[_pc] = _elem
                            _union_info.extend(_v[2])
                        if _union_seq != list(greedy_seq):
                            totalDict[count][0][("lossless_hap", 2 + _u)] = [
                                _union_seq, set(), _union_info
                            ]
        if revert:
            refSeq = reverse_complement_table(refSeq)
        snp_kept = {}  # variant set -> the carriers its combinations keep (2.10.0)
        for count in totalDict:
            createdNewLayer = True
            # capped -> range(0): the single greedy entry is already in level 0
            for size in range(0 if capped else countIUPAC):  # else: full enumeration
                if createdNewLayer:
                    createdNewLayer = False
                else:
                    break
                totalDict[count][size + 1] = dict()
                # for each snp in target (fixpoint)
                for key in totalDict[count][size]:
                    # for each other snp in target (> fixpoint)
                    for newkey in totalDict[count][0]:
                        if newkey[-2] > key[-2]:
                            resultSet = totalDict[count][size][key][1].intersection(
                                totalDict[count][0][newkey][1]
                            )  # extract intersection of sample to generate possible multisnp target
                            if len(resultSet) > 0:  # if set is not null
                                createdNewLayer = True
                                # add new snp to preceding target seq with snp
                                replaceTarget1 = totalDict[count][0][newkey][0].copy()
                                replaceTarget2 = totalDict[count][size][key][0].copy()
                                replaceTarget2[newkey[0]] = replaceTarget1[newkey[0]]
                                listInfo2 = totalDict[count][size][key][2].copy()
                                listInfo2.extend(totalDict[count][0][newkey][2])
                                # add to next level the modified seq and set of samples and info of snp
                                combinedKey = key + newkey
                                totalDict[count][size + 1][combinedKey] = [
                                    replaceTarget2,
                                    resultSet,
                                    listInfo2,
                                ]
                                # NOTE (paired with the deferred peel below): the
                                # phased dedup subtraction USED to run HERE, emptying
                                # the parent combo and the level-0 seed as soon as a
                                # combo was formed. But deeper levels grow ONLY by
                                # crossing against the level-0 seeds (line above:
                                # `for newkey in totalDict[count][0]`); emptying those
                                # seeds mid-loop starved levels >= 2 (a sample carrying
                                # k>=4 cis alts got "used up" into disjoint 2-SNP pairs
                                # and its maximal k-combo could never form -> the true
                                # 0-mismatch haplotype was dropped). We keep the growth
                                # loop mutation-free so the FULL lattice forms, then do
                                # the dedup once, after the loop, in the deferred peel.
                                # DO NOT re-add any in-loop subtraction here or the
                                # under-report bug returns.

            # Deferred phased dedup ("peel"): now that the full combination lattice is
            # built (level-0 seeds were never emptied), attribute each sample to the
            # single MAXIMAL cis combo containing all of its co-occurring alt alleles,
            # and remove it from every shorter (ancestor) combo/seed. This reproduces
            # the exact maximal-combo-only attribution the old in-loop subtraction
            # intended, without starving the growth. Phased only: unphased cannot prove
            # cis, so it keeps every sample on every sub-combo (the conservative
            # superset) -- Phase B is skipped there, leaving that path byte-identical.
            # Capped (greedy) path has a single level-0 entry per haplotype (nothing to
            # peel), so it is skipped too.
            if haplotype_check and not capped:
                # position+allele set of every combo key: keys alternate
                # (pos, elem, pos, elem, ...), so pairs (k[0],k[1]),(k[2],k[3]),...
                # An ancestor is a combo whose (pos,elem) set is a STRICT subset -- the
                # (pos,elem) form (not pos-only) guarantees we peel a lower combo only
                # when its alleles match the higher one at the shared positions, so a
                # multiallelic / divergent-allele sibling that merely shares positions
                # is never wrongly peeled.
                posset = {}
                for lvl in totalDict[count]:
                    for k in totalDict[count][lvl]:
                        posset[(lvl, k)] = frozenset(zip(k[0::2], k[1::2]))
                levels_desc = sorted(totalDict[count].keys(), reverse=True)
                for hi in levels_desc:
                    for hk, hv in totalDict[count][hi].items():
                        if not hv[1]:  # no samples on this combo -> nothing to peel with
                            continue
                        hpos = posset[(hi, hk)]
                        for lo in totalDict[count]:
                            if lo >= hi:
                                continue
                            for lk in totalDict[count][lo]:
                                if posset[(lo, lk)] < hpos:  # strict allelic-prefix ancestor
                                    totalDict[count][lo][lk][1] = (
                                        totalDict[count][lo][lk][1] - hv[1]
                                    )

            # 2.10.0 (per-sample, not the capped worst case): a carrier whose haplotype
            # also holds an indel that changes the target's bases leaves the combination
            # it is on (its slot here, ``count``, on a phased dataset).
            if snp_filter is not None and not capped:
                _filter_snp_lattice(totalDict[count], count if haplotype_check else None,
                                    snp_unphased, snp_filter, snp_kept)

            refSeq_with_bulges = list(refSeq)
            for pos, char in enumerate(realTarget):
                if char == "-":
                    refSeq_with_bulges.insert(pos, "-")

            for position_t, char_t in enumerate(refSeq_with_bulges[pos_beg:pos_end]):
                if char_t.upper() != guide_no_pam[position_t]:
                    tmp_pos_mms = position_t
                    if guide_no_pam[position_t] != "-":
                        refSeq_with_bulges[pos_beg + position_t] = char_t.lower()
            # ref sequence with bulges
            refSeq_with_bulges = "".join(refSeq_with_bulges)

            for level in totalDict[count]:
                for key in totalDict[count][level]:
                    # Normally a variant row needs >=1 carrier; on a registry-only
                    # install (#136) there is no carrier source, so emit the site
                    # anyway with a degraded ("NA") Samples column (set below).
                    if len(totalDict[count][level][key][1]) > 0 or registry_only_mode:
                        if revert:
                            totalDict[count][level][key][0] = reverse_complement_table(
                                "".join(totalDict[count][level][key][0])
                            )
                        else:
                            totalDict[count][level][key][0] = "".join(
                                totalDict[count][level][key][0]
                            )

                        final_line = split.copy()

                        target_to_list = list(totalDict[count][level][key][0])
                        for pos, char in enumerate(realTarget):
                            if char == "-":
                                target_to_list.insert(pos, "-")

                        mm_new_t = 0
                        tmp_pos_mms = 0
                        for position_t, char_t in enumerate(
                            target_to_list[pos_beg:pos_end]
                        ):
                            if char_t.upper() != guide_no_pam[position_t]:
                                mm_new_t += 1
                                tmp_pos_mms = position_t
                                if guide_no_pam[position_t] != "-":
                                    target_to_list[pos_beg + position_t] = (
                                        char_t.lower()
                                    )

                        # pam respect input PAM after IUPAC resolution
                        pam_ok = True
                        for pam_chr_pos, pam_chr in enumerate(
                            target_to_list[pam_begin:pam_end]
                        ):
                            if pam_chr.upper() not in iupac_code_set[pam[pam_chr_pos]]:
                                pam_ok = False

                        target_pam_ref = refSeq_with_bulges[pam_begin:pam_end]
                        found_creation = False
                        for pos_pam, pam_char in enumerate(target_pam_ref):
                            # ref char not in set of general pam char
                            if (
                                not iupac_code_set[pam[pos_pam]]
                                & iupac_code_set[pam_char]
                            ):
                                found_creation = True
                        # value of mm and bulges is over allowed threshold, discard target
                        if mm_new_t - int(split[8]) > allowed_mms:
                            continue
                        # --max-degeneracy: a row the phased lattice built is carried by
                        # its carriers on one haplotype; any other resting on more
                        # ambiguous columns than the budget is withheld
                        elif pam_ok and not _withheld_by_degeneracy(
                            target_to_list, refSeq_with_bulges, guide_no_pam,
                            haplotype_check and not capped,
                        ):
                            final_line[2] = "".join(target_to_list)
                            final_line[7] = str(mm_new_t - int(final_line[8]))
                            # total differences between targets and guide (mismatches + bulges)
                            final_line[9] = str(mm_new_t)
                            if found_creation:
                                final_line[10] = "".join(
                                    target_to_list[pam_begin:pam_end]
                                )
                            # degraded Samples sentinel on a registry-only install
                            # (empty carrier set) -- "NA" round-trips through the
                            # downstream integrator like the reference-row case,
                            # avoiding the ""->NaN->IndexError hazard (#136).
                            final_line[12] = (
                                ",".join(totalDict[count][level][key][1])
                                if totalDict[count][level][key][1]
                                else "NA"
                            )
                            tmp_matrix = np.array(totalDict[count][level][key][2])
                            if tmp_matrix.shape[0] > 1:
                                final_line[15] = ",".join(tmp_matrix[:, 0])
                                final_line[16] = ",".join(tmp_matrix[:, 1])
                                final_line[17] = ",".join(tmp_matrix[:, 2])
                            else:
                                final_line[15] = str(tmp_matrix[0][0])
                                final_line[16] = str(tmp_matrix[0][1])
                                final_line[17] = str(tmp_matrix[0][2])
                            # report ref DNA seq of target
                            final_line.append(refSeq_with_bulges)
                            # number to activate ref score calculation (active if target is alternative)
                            final_line.append(33)
                            # position of tmp_mms (removed later after processing)
                            final_line.append(tmp_pos_mms)
                            # append processed target to cluster to save
                            cluster_to_save.append(final_line)
                            # 2.5.2 SNP+SNP co-occurrence companion (registry-only /
                            # capped / population-level finalizer): this path does NOT compute a
                            # confirmed-cis phase, so a multi-SNP off-target is recorded
                            # PUTATIVE (conservative). GATED on ``myreg`` + >=2 SNPs.
                            _record_snp_snp_cooc(final_line, "PUTATIVE")
                            # ADDITIVE (Phase 3c): record this VARIANT off-target's
                            # identity + creating-variant (SNP) columns for the
                            # companion population-summary TSV. GATED on ``myreg``
                            # (built later at module scope) so it is a no-op / empty
                            # collection on any legacy install; deduped by identity so
                            # per-haplotype / per-score duplicates collapse to one row.
                            # This reads ONLY final_line columns and never mutates it,
                            # so the bestMerge output is byte-identical.
                            _collect_variant_off_target(final_line)
        if snp_filter is not None and not capped:
            _count_snp_row_drops(snp_filter, snp_kept)


def _cfd_from_alignment(aligned_crrna, aligned_proto):
    """CFD for one in-place display alignment (crRNA/proto include the PAM, gaps '-' in
    place). Position-aware bulge scoring via cfd_score_bulge_aware (clean-room base); falls
    back to the bulge-agnostic clean-room scorer only if the helper is unavailable."""
    if _cfd_bulge_aware is not None:
        return _cfd_bulge_aware(
            aligned_crrna, aligned_proto, mm_scores, pam_scores, do_scores=do_scores
        )
    # fallback if the bulge-aware helper is somehow unavailable: the bulge-agnostic
    # clean-room base on the gap-deleted alignment (no PAM-proximal correction). Never
    # taken on a normal install, where the helper is shipped alongside.
    up = aligned_proto.upper()
    return _cfd_clean(aligned_crrna, up[:-3], up[-2:], (mm_scores, pam_scores))


def preprocess_CFD_score(target):
    # preprocess target then calculate CFD score. A single bulge-aware path handles DNA
    # bulges, RNA bulges, combined bulges, and mismatch-only rows uniformly: the crRNA
    # (target[1]) carries DNA-bulge gaps, the aligned protospacer (alt=target[2],
    # ref=target[-4]) carries RNA-bulge gaps; both include the trailing PAM.
    if do_scores:
        cfd_score = _cfd_from_alignment(target[1], target[2])
        # append to target the CFD score of the aligned sequence (alt or ref)
        target.append("{:.3f}".format(cfd_score))
        # -3 position is a placeholder for ref score
        if target[-3] == 55:  # if 55 sequence is ref so no score have to be calculated
            target[-3] = "{:.3f}".format(cfd_score)
        if target[-3] == 33:  # if 33 sequence is alt so ref score must be calculated
            cfd_ref_score = _cfd_from_alignment(target[1], target[-4])
            target[-3] = "{:.3f}".format(cfd_ref_score)
    else:
        # no score calculated, append -1 in CFD score and in position -3 insert -1 value (-1 means no score calculated)
        cfd_score = -1
        target.append("{:.3f}".format(cfd_score))
        target[-3] = "{:.3f}".format(cfd_score)
    # print(target)
    # print('cfd', cfd_score)
    return target


def preprocess_CRISPR_BULGE_score(cluster_targets):
    """CRISPR-Bulge scores of one batch of rows: cbulge_rows.score_rows (one body, shared
    with the indel post-analysis and with the merge of a post-analysis cut into pieces,
    merge_pieces.py, which scores the pieces' rows in the batches one process forms)."""
    return _cbr.score_rows(cluster_targets, do_scores)

def calculate_scores(cluster_to_save):
    # function to calculate score for each input target
    # input is target line splitted in list format
    # list of functions to calculate specific score (to add a score, simply add your function to this call and update the clusters list in return)
    cluster_with_CFD_score = list()
    cluster_with_CRISPR_BULGE_score = list()

    for target in cluster_to_save:  # calculate CFD score for each target
        target_CFD = target.copy()
        cluster_with_CFD_score.append(preprocess_CFD_score(target_CFD))

    # second (ML) score column = CRISPR-Bulge (the legacy RandomForest scorer was retired). Written to the same
    # .bestCRISPR_BULGE.txt / CRISPR_BULGE_score column names (stable identifiers; the report + web
    # label the column "CRISPR-Bulge"). The variable name is legacy.
    cluster_with_CRISPR_BULGE_score = preprocess_CRISPR_BULGE_score(cluster_to_save)

    # REMOVED TO CHECK IF FILE IS RETURN WITH IDENTICAL ROWS COUNT

    # analyze CFD scored targets, returning for each guide,chr,cluster_pos the highest scoring target (or multiple in case of equal)
    # df_CFD = pd.DataFrame(cluster_with_CFD_score, columns=['Bulge_type', 'crRNA', 'DNA', 'Chromosome',
    #                                                        'Position', 'Cluster_Position', 'Direction', 'Mismatches',
    #                                                        'Bulge_Size', 'Total', 'PAM_gen', 'Var_uniq', 'Samples', 'Annotation_Type',
    #                                                        'Real_Guide', 'rsID', 'AF', 'SNP', 'Reference_target', 'CFD',
    #                                                        'Seq_in_cluster', 'CFD_ref'])
    # # group by over real_guide,chr,cluster_pos to avoid mixing targets
    # # select lowest count of mm+bul
    # idx_fewest_mm_bul = df_CFD.groupby(['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples'])[
    #     'Total'].transform(min) == df_CFD['Total']
    # df_CFD_fewest = df_CFD[idx_fewest_mm_bul]
    # df_CFD_fewest.drop_duplicates(
    #     ['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples', 'Mismatches', 'Bulge_Size'], inplace=True)
    # # select highest score
    # idx_max_score = df_CFD.groupby(['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples'])[
    #     'CFD'].transform(max) == df_CFD['CFD']
    # df_CFD_best_score = df_CFD[idx_max_score]
    # # remove duplicate rows (possible due to haplotypes and variants)
    # df_CFD_best_score.drop_duplicates(['Real_Guide', 'Chromosome',
    #                                    'Cluster_Position', 'SNP', 'Samples', 'CFD'], inplace=True)
    # frames = [df_CFD_fewest, df_CFD_best_score]
    # df_CFD = pd.concat(frames)
    # cluster_with_CFD_score = df_CFD.values.tolist()

    # df_CRISPR_BULGE = pd.DataFrame(cluster_with_CRISPR_BULGE_score, columns=['Bulge_type', 'crRNA', 'DNA', 'Chromosome',
    #                                                              'Position', 'Cluster_Position', 'Direction', 'Mismatches',
    #                                                              'Bulge_Size', 'Total', 'PAM_gen', 'Var_uniq', 'Samples', 'Annotation_Type',
    #                                                              'Real_Guide', 'rsID', 'AF', 'SNP', 'Reference_target', 'CFD',
    #                                                              'Seq_in_cluster', 'CFD_ref'])
    # # select lowest count of mm+bul
    # idx_fewest_mm_bul = df_CRISPR_BULGE.groupby(['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples'])[
    #     'Total'].transform(min) == df_CRISPR_BULGE['Total']
    # df_CRISPR_BULGE_fewest = df_CRISPR_BULGE[idx_fewest_mm_bul]
    # df_CRISPR_BULGE_fewest.drop_duplicates(
    #     ['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples', 'Mismatches', 'Bulge_Size'], inplace=True)
    # # select highest score
    # idx_max_score = df_CRISPR_BULGE.groupby(['Real_Guide', 'Chromosome', 'Cluster_Position', 'SNP', 'Samples'])[
    #     'CFD'].transform(max) == df_CRISPR_BULGE['CFD']
    # df_CRISPR_BULGE_best_score = df_CRISPR_BULGE[idx_max_score]
    # # remove duplicate rows (possible due to haplotypes and variants)
    # df_CRISPR_BULGE_best_score.drop_duplicates(['Real_Guide', 'Chromosome',
    #                                       'Cluster_Position', 'SNP', 'Samples', 'CFD'], inplace=True)
    # frames = [df_CRISPR_BULGE_fewest, df_CRISPR_BULGE_best_score]
    # df_CRISPR_BULGE = pd.concat(frames)
    # cluster_with_CRISPR_BULGE_score = df_CRISPR_BULGE.values.tolist()

    return [cluster_with_CFD_score, cluster_with_CRISPR_BULGE_score]


def _collect_needed_dict_keys(cluster_path, chrom, spans=None):
    """Return the SNP-dictionary keys ('<chrom>,<1-based pos>') this chromosome's
    targets will query. iupac_decomposition() calls retrieveFromDict() for each
    genomic position spanned by a target that contains an IUPAC code, so we take the
    full span of every such target -- a SUPERSET of the exact query set, so no
    queried position is ever missed. This lets us load only these entries instead of
    the whole per-chromosome dictionary (a 1000G+HGDP chr2 dict is ~13 GB on disk,
    ~26 GB via json.load; loading only the queried positions keeps peak RAM small).
    ``spans`` (a list), when given, gets the (first, last) reference positions (0-based,
    inclusive) of such targets, each span once (2.10.0: a dense window has a hundred raw
    targets or more, one per alignment, and every reader of the spans reads a set of them:
    read once each, the SNP-row indel-store start-up took 227 s on chr22 and an hour on
    IGH, nearly all of it for repeats)."""
    needed = set()
    seen = set()
    try:
        with open(cluster_path) as fh:
            fh.readline()  # skip header
            for line in fh:
                split = line.rstrip("\n").split("\t")
                if len(split) <= 4:
                    continue
                target = split[2]
                if not any((c in iupac_nucleotides) for c in target):
                    continue
                try:
                    start = int(split[4])
                except (ValueError, IndexError):
                    continue
                span = len(target.replace("-", ""))
                if (start, span) in seen:
                    continue
                seen.add((start, span))
                for p in range(start, start + span):
                    needed.add(chrom + "," + str(p + 1))
                if spans is not None:
                    spans.append((start, start + span - 1))
    except OSError:
        pass
    return needed


def _resolve_indel_genotype_path(dict_path, chrom):
    """The phased indel genotype store of ``chrom`` (build_indel_genotypes) from the SNP
    dict path: ``<...>/Dictionaries/indel_genotypes_<vcf>/gt_indel_<chrom>.tsv.gz``, the
    one analisi_indels_NNN.py reads, or None when absent (its MNV file, beside it, is read
    with it: _SnpRowIndels). MIRRORS ``_resolve_genotype_paths``."""
    dict_dir = os.path.dirname(dict_path)
    name = os.path.basename(dict_dir)
    suffix = name[len("dictionaries_"):] if name.startswith("dictionaries_") else name
    path = os.path.join(os.path.dirname(dict_dir), "indel_genotypes_" + suffix,
                        "gt_indel_" + str(chrom) + ".tsv.gz")
    return path if os.path.isfile(path) else None


def _snp_indel_frame_keys(store, spans, chrom):
    """The dictionary keys a haplotype is read over around each SNP target an indel of
    ``store`` (_SnpRowIndels) changes (indel_snp_cis.snp_target_frame, with every
    indel of the store there): positions outside the target the dictionary path needs
    the alleles of, besides the target's own."""
    keys = set()
    for lo, hi in spans:
        touching = store.touching(lo, hi)
        if not touching:
            continue
        # a reading's frame is sized by the target's indels a haplotype holds and the
        # store's indels it reaches there: twice widened, these keys hold any of them
        first, last = _isc.snp_target_frame(lo, hi, store.near(lo - 1, hi + 1))
        first, last = _isc.snp_target_frame(lo, hi, store.near(first, last))
        for p in range(max(first, 0), last + 1):
            keys.add(chrom + "," + str(p + 1))
    return keys


def _load_dict_targeted(dict_path, needed_keys):
    """Load ONLY `needed_keys` from the per-chromosome SNP dictionary, streaming the
    JSON (ijson) so peak RAM is proportional to the queried off-target positions, not
    the whole file. Also derives the dataset phasing flag from the streamed genotype
    separators ('|' phased vs '/' unphased), exactly as the previous whole-dict scan
    did. Returns (mydict, haplotype_check). Falls back to a filtered json.load when
    ijson is unavailable (correct, but reads the whole file into RAM once).

    Prefers a gzip-compressed dict (``my_dict_<chrom>.json.gz``) when present, so a
    batteries install keeps the per-sample dicts compressed on disk (~40-50GB instead
    of ~152GB) and reads them on the fly; falls back to a plain ``.json`` for older /
    uncompressed installs. ijson and json.load both stream through a gzip file object
    transparently."""
    # resolve .gz-vs-plain (prefer the compressed file when it exists)
    if os.path.exists(dict_path + ".gz"):
        dict_path = dict_path + ".gz"
    _is_gz = dict_path.endswith(".gz")
    result = {}
    haplo = False
    decided = False
    try:
        import ijson
        with (gzip.open(dict_path, "rb") if _is_gz else open(dict_path, "rb")) as fh:
            for key, value in ijson.kvitems(fh, ""):
                if not decided and isinstance(value, str):
                    if "|" in value:
                        haplo, decided = True, True
                    elif "/" in value:
                        decided = True
                if key in needed_keys:
                    result[key] = value
        return result, haplo
    except ImportError:
        with (gzip.open(dict_path, "rt") if _is_gz else open(dict_path)) as fh:
            full = json.load(fh)
        for key, value in full.items():
            if not decided and isinstance(value, str):
                if "|" in value:
                    haplo, decided = True, True
                elif "/" in value:
                    decided = True
            if key in needed_keys:
                result[key] = value
        del full
        return result, haplo


def _resolve_registry_paths(dict_path, chrom):
    """Resolve a Tier-0 registry (bin, idx) for ``chrom`` from the SNP dict path,
    or return None if no registry is present.

    Layout mirrors the dicts: the search pipeline passes ``dict_path`` as
    ``<...>/Dictionaries/dictionaries_<vcf>/my_dict_<chrom>.json`` (see
    post_analisi_snp.sh). The registry lives alongside it as
    ``<...>/Dictionaries/registry_<vcf>/reg_<chrom>.bin`` + ``.idx``. We derive it
    by swapping the ``dictionaries_`` folder prefix for ``registry_`` and the
    ``my_dict_<chrom>.json[.gz]`` file for ``reg_<chrom>.bin``/``.idx``. Detection
    is by FILE EXISTENCE only -- absence => None => legacy path unchanged."""
    dict_dir = os.path.dirname(dict_path)
    parent = os.path.dirname(dict_dir)
    dict_folder_name = os.path.basename(dict_dir)
    if dict_folder_name.startswith("dictionaries_"):
        reg_folder_name = "registry_" + dict_folder_name[len("dictionaries_"):]
    else:
        # non-standard layout: try a sibling "registry_<same suffix>" then a
        # co-located registry dir; either way we only USE it if the files exist.
        reg_folder_name = "registry_" + dict_folder_name
    reg_dir = os.path.join(parent, reg_folder_name)
    bin_path = os.path.join(reg_dir, "reg_" + str(chrom) + ".bin")
    idx_path = os.path.join(reg_dir, "reg_" + str(chrom) + ".idx")
    if os.path.exists(bin_path) and os.path.exists(idx_path):
        return bin_path, idx_path
    return None


def _resolve_genotype_paths(dict_path, chrom):
    """Resolve a Tier-1 genotype store (bin, idx) for ``chrom`` from the SNP dict
    path, or return None if no genotype tier is present.

    MIRRORS ``_resolve_registry_paths`` exactly, only swapping the folder prefix
    (``dictionaries_`` -> ``genotypes_``) and the per-chromosome file naming
    (``my_dict_<chrom>.json[.gz]`` -> ``gt_<chrom>.bin`` + ``gt_<chrom>.idx``):
    the store lives alongside the dicts + registry as
    ``<...>/Dictionaries/genotypes_<vcf>/gt_<chrom>.bin`` + ``.idx``. Detection is
    by FILE EXISTENCE only -- absence => None => no genotype tier (Samples come
    from the dict, unchanged)."""
    dict_dir = os.path.dirname(dict_path)
    parent = os.path.dirname(dict_dir)
    dict_folder_name = os.path.basename(dict_dir)
    if dict_folder_name.startswith("dictionaries_"):
        gt_folder_name = "genotypes_" + dict_folder_name[len("dictionaries_"):]
    else:
        # non-standard layout: try a sibling "genotypes_<same suffix>"; either way
        # we only USE it if the files exist.
        gt_folder_name = "genotypes_" + dict_folder_name
    gt_dir = os.path.join(parent, gt_folder_name)
    bin_path = os.path.join(gt_dir, "gt_" + str(chrom) + ".bin")
    idx_path = os.path.join(gt_dir, "gt_" + str(chrom) + ".idx")
    if os.path.exists(bin_path) and os.path.exists(idx_path):
        return bin_path, idx_path
    return None


def _write_population_summary_companion():
    """ADDITIVE companion population-summary write. FULLY GUARDED + GATED on ``myreg``.

    Writes ``<outputFile>.population_summary.tsv`` -- a SEPARATE file next to the
    bestMerge / output stem, one row per VARIANT off-target keyed by the SAME identity
    columns the bestMerge uses (Chromosome, Position, Direction, crRNA, DNA) plus the
    creating SNP column, so it can be joined back. It NEVER touches the existing
    bestMerge / altMerge / integrated_results columns or the Samples column.

    Gate: when ``myreg`` is None (legacy / dict-only install, and any old deploy
    without the population-summary modules) this writes NOTHING (no file created) --
    BYTE-IDENTICAL legacy behavior. Any error is caught + logged + skipped here, so
    the companion write can NEVER break the run.

    The single dataset-wide ``phased`` flag is resolved by the companion writer
    (explicit -> gt manifest -> detect from GT strings -> conservative default), and
    we feed it the phasing already sniffed from the dict scan (``haplotype_check``) so
    a dict-backed run agrees with the dict decomposition's cis/trans handling.
    """
    if myreg is None:
        return  # GATE: no registry -> byte-identical legacy behavior (no file)
    if _popsum is None or _popsum_companion is None or _t0c is None:
        return  # modules absent (old deploy) -> no companion summary
    try:
        # The sample axis + ploidy model for THIS chromosome. Prefer the genotype
        # tier's axis (needed for exact multi-variant combinations); fall back to the
        # registry's axis if the reader exposes one, else None (single-variant rows
        # still resolve straight from the registry).
        axis = None
        if mygt is not None and hasattr(mygt, "_axis"):
            axis = mygt._axis
        elif hasattr(myreg, "axis"):
            try:
                axis = myreg.axis()
            except Exception:
                axis = None
        ploidy_of = _t0c.ploidy_of_for_chrom(current_chr)
        out_path = outputFile + ".population_summary.tsv"

        # chrX pseudoautosomal (PAR) correctness for k>=2 co-occurrence AF: PAR is
        # diploid for BOTH sexes while non-PAR males are haploid. Pass a POSITION
        # selector so summarize() routes each off-target's joint denominator to the
        # right regime. Other chromosomes keep the single panel (panel stays None ->
        # write_companion builds it once). Never fatal: fall back to None on error.
        _par_panel = None
        if axis is not None and current_chr.lower() in ("chrx", "x") \
                and getattr(_popsum, "Panel", None) is not None:
            try:
                _par_panel = _t0c.chrx_par_panels(axis, _popsum.Panel)
            except Exception:
                _par_panel = None

        # Aggregate per-row companion errors into ONE summary line per chromosome
        # instead of one print per skipped off-target (a dense registry-only run
        # produced ~7,355 near-identical lines). Keep the first message as an
        # exemplar so a real (non-degradation) failure is still visible.
        _row_err = {"n": 0, "first": None}

        def _on_row_error(ot, err):
            _row_err["n"] += 1
            if _row_err["first"] is None:
                _row_err["first"] = str(err)

        wrote = _popsum_companion.write_companion(
            out_path,
            _variant_off_targets,
            myreg,
            mygt,
            axis,
            ploidy_of,
            _popsum,
            panel_cls=getattr(_popsum, "Panel", None),
            panel=_par_panel,  # chrX: PAR-aware position selector (None elsewhere)
            # dataset-wide phasing already sniffed from the dict scan; the writer
            # still resolves manifest/detect when this is False-by-default and a gt
            # tier is present.
            phased=(True if haplotype_check else None),
            global_group_id=(t0_reg.GLOBAL_GROUP_ID if t0_reg is not None else "global"),
            observed_gt_strings=None,
            on_error=_on_row_error,
        )
        if wrote:
            print(
                "Wrote population-summary companion (%d variant off-target row[s]) to %s"
                % (len(_variant_off_targets), out_path)
            )
            if _row_err["n"]:
                print(
                    "population-summary companion: %d off-target row[s] on %s could "
                    "not be summarized (e.g. %s)"
                    % (_row_err["n"], current_chr, _row_err["first"])
                )
    except Exception as _ps_err:  # ADDITIVE + guarded: never break the run
        print("population-summary companion skipped for", current_chr, "-", _ps_err)


def _write_zygosity_companion():
    """ADDITIVE zygosity companion write. Guarded and gated exactly as the
    phase-confirmation companion beside it; the file's shape and the reasoning behind
    it live in ``carrier_zygosity_companion``.

    It NEVER touches bestMerge or the Samples column, so the byte-identical legacy path
    is unaffected; any error is caught, logged and skipped."""
    if mygt is None or _zyg_companion is None:
        return  # GATE: no genotype tier -> no dict-less enumeration -> no companion
    if not _zygosity_rows:
        return  # nothing phase-resolved on this chromosome
    try:
        out_path = outputFile + ".carrier_zygosity.tsv"
        n = _zyg_companion.write_companion(out_path, _zygosity_rows)
        print("Wrote carrier-zygosity companion (%d phase-resolved haplotype row[s]) "
              "to %s" % (n, out_path))
    except Exception as _zg_err:  # ADDITIVE + guarded: never break the run
        print("carrier-zygosity companion skipped for", current_chr, "-", _zg_err)


def _write_phase_confirmation_companion():
    """ADDITIVE phase-confirmation companion write. FULLY GUARDED + GATED on the
    dict-less branch (``mygt``).

    Writes ``<outputFile>.phase_confirmation.tsv`` -- a SEPARATE joinable file next to
    the output stem, one row per dict-less variant off-target: identity columns + the
    CONFIRMED/PUTATIVE flag. It NEVER touches the bestMerge / Samples columns (the flag
    is out of band) so the byte-identical legacy path is unaffected.

    Gate: when ``mygt`` is None (legacy / dict-only install, or an old deploy without
    the enumerator) NOTHING is written -- byte-identical legacy behavior. Any error is
    caught + logged + skipped so this can NEVER break the run."""
    if mygt is None or _phase_companion is None:
        return  # GATE: no genotype tier -> no dict-less enumeration -> no companion
    if not _phase_confirmation_rows:
        return  # nothing enumerated (no variant off-targets on this chromosome)
    try:
        out_path = outputFile + ".phase_confirmation.tsv"
        n = _phase_companion.write_companion(out_path, _phase_confirmation_rows)
        print(
            "Wrote phase-confirmation companion (%d variant off-target row[s]) to %s"
            % (n, out_path)
        )
    except Exception as _pc_err:  # ADDITIVE + guarded: never break the run
        print("phase-confirmation companion skipped for", current_chr, "-", _pc_err)


def _write_snp_snp_cooc_companion():
    """ADDITIVE SNP+SNP co-occurrence companion write. FULLY GUARDED + GATED on
    ``myreg`` (a variant-aware 2.5.x install: dict-less genotyped OR registry-only).

    Writes ``<outputFile>.snp_snp_cooc.tsv`` -- a SEPARATE joinable file, one row per
    variant off-target that USES >=2 co-occurring SNP alts, with the CONFIRMED/PUTATIVE
    phase + the conservative min-AF joint bound. Byte-identical on a legacy dict install
    (``myreg`` None -> nothing recorded, nothing written). Any error is caught + skipped."""
    if myreg is None or _snpsnp_companion is None:
        return  # GATE: no registry -> not a 2.5.x variant install -> no companion
    if not _snp_snp_cooc_rows:
        return  # no off-target used >=2 co-occurring SNPs on this chromosome
    try:
        out_path = outputFile + ".snp_snp_cooc.tsv"
        n = _snpsnp_companion.write_companion(out_path, _snp_snp_cooc_rows)
        print(
            "Wrote SNP+SNP co-occurrence companion (%d off-target row[s]) to %s"
            % (n, out_path)
        )
    except Exception as _sc_err:  # ADDITIVE + guarded: never break the run
        print("SNP+SNP co-occurrence companion skipped for", current_chr, "-", _sc_err)


# INPUT AND SETTINGS
# fasta of the reference chromosome
inFasta = open(sys.argv[1], "r")
current_chr = inFasta.readline().strip().replace(">", "")  # lettura fasta del chr
genomeStr = inFasta.readlines()  # lettura fasta del chr
genomeStr = "".join(genomeStr).upper()
# string of the whole chromosome on single line
genomeStr = genomeStr.replace("\n", "")
# targets clusterized by chr and ordered by position
inTarget = open(sys.argv[3], "r")
# text file with PAM sequence and length
inPAMfile = open(sys.argv[4], "r")
# outfile path
outputFile = sys.argv[5]
# max allowed mismatches in search (to validate ref targets in alternative case)
allowed_mms = int(sys.argv[6])
# column of bulges count
bulge_pos = 8
# header to insert into final file
header = "#Bulge_type\tcrRNA\tDNA\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tReference"
# cfd graphs pre-processing (deprecated)
cfd_for_graph = {"ref": [0] * 101, "var": [0] * 101}

# OUT BEST FILES FOR EACH SCORING SYSTEM

# file with best CFD targets
cfd_best = open(outputFile + ".bestCFD.txt", "w+")
cfd_best.write(header + "\tCFD\n")  # Write header

# file with best mm+bul targets
mmblg_best = open(outputFile + ".bestmmblg.txt", "w+")
mmblg_best.write(header + "\tCFD\n")  # Write header

# file with best CRISPR-Bulge targets; in a piece of a post-analysis cut into pieces
# (CRISPRME_POSTPROC_PIECE=1), its rows unscored with their input line, for the merge
# (merge_pieces.py) to score them in the batches one process forms
if _PIECE:
    crispr_bulge_best = None
    cbulge_rows_out = open(outputFile + ".cbulge_rows.jsonl", "w")
else:
    crispr_bulge_best = open(outputFile + ".bestCRISPR_BULGE.txt", "w+")
    crispr_bulge_best.write(header + "\tCFD\n")  # Write header
    cbulge_rows_out = None

# High-variant-density cap, in bits: a protospacer window overlapping many ambiguity codes
# (dense/hypervariable regions, e.g. MHC and the immunoglobulin loci, and unbounded for
# unphased VCFs) spells up to 2^bits sequences (window_density.sequences: 2 for each of
# R/Y/S/W/K/M, 3 for each of B/D/H/V, 4 for each Q), and the dictionary path would enumerate
# as many combinations of its alleles. Above 2^CRISPRME_IUPAC_CAP it reports the window by its
# greedy worst-case alignment instead; every path lists such a window, and any spelling
# 2^HYPERDENSE_BITS sequences or more whatever the cap, in this BED (with its bits, its
# four-allele positions, and whether a greedy worst case stands for it), so a real
# off-target risk is still surfaced without the combinatorial blow-up. Up to 2.8.1 the cap
# counted ambiguous positions: the same number where each holds one ALT. -1 disables it.
IUPAC_CAP = int(os.environ.get("CRISPRME_IUPAC_CAP", str(_wd.DEFAULT_IUPAC_CAP)))

# Load ONLY the SNP-dictionary entries this chromosome's targets actually query,
# streaming the (up to ~26 GB) per-chromosome dict so peak RAM stays proportional to
# the off-targets, not the dataset. Previously this json.load()ed the entire
# chromosome dictionary, which OOM-killed the run on genome-wide 1000G+HGDP searches
# (and cascaded into the cryptic "Killed ... EmptyDataError" downstream).
haplotype_check = False
mydict = {}
dict_tier_present = False  # True once a per-sample dict FILE loads (mode 1); stays
#                            False on a dict-less install (modes 2/3) -- the reliable
#                            "dict absent" signal for the registry-only guard (#136).

def _read_snp_row_indels(spans, needed_keys):
    """In a per-sample search, read the indels of the phased indel genotype store near
    this chromosome's SNP targets ``spans`` (see _snp_row_slot_filter), and add to
    ``needed_keys`` the dictionary keys a haplotype is read over around a target one of
    them changes. None (no SNP row loses a carrier) in a population-level search, with
    CRISPRME_INDEL_SNP=0, with no store, or when it cannot be read."""
    if (_isc is None or _FAST_MODE or not spans
            or os.environ.get("CRISPRME_INDEL_SNP", "1") not in ("1", "true", "True", "yes")):
        return None
    try:
        path = _resolve_indel_genotype_path(sys.argv[2], current_chr)
        if path is None:
            return None
        t0 = time.time()
        store = _SnpRowIndels(path, spans, _SNP_INDEL_MARGIN)
        if store.mnv_error is not None:
            # (2.10.1) its MNV file cannot be read to its end: the chromosome is read as with
            # a store of 2.10.0, which has none, the indel file as it is (stdout, never
            # stderr: the run's own record of it)
            _name = os.path.basename(os.path.dirname(path))
            print(_big.mnv_unreadable_note(
                _name[len("indel_genotypes_"):] if _name.startswith("indel_genotypes_")
                else _name, current_chr, store.mnv_path, store.mnv_error,
                "no per-sample SNP row loses a carrier for an MNV inside its target"),
                flush=True)
        needed_keys |= _snp_indel_frame_keys(store, spans, current_chr)
        print(f"Read {len(store)} indel(s) of the phased indel genotype store near "
              f"{current_chr}'s SNP targets in {time.time() - t0:.1f}s")
        return store
    except Exception as err:  # never break the SNP post-analysis on the store
        print("No phased indel genotype store (or unreadable) for", current_chr, "-", err)
        return None


_iupac_spans = []
_dict_copy = None
if _DICT_COPY is not None:
    # a piece: the dictionary keys of the whole chromosome, read once by the pool
    # (CRISPRME_POSTPROC_PREPARE below); never silently without them (a file that is not
    # such a copy stops the piece). A file of the run's output folder: it is read as JSON,
    # which runs no code whoever wrote it.
    _dict_copy = _pp.read_dict_copy(_DICT_COPY)
try:
    _needed_keys = _collect_needed_dict_keys(sys.argv[3], current_chr, _iupac_spans)
    # 2.10.0: read before the dictionary, which then also reads the alleles around a
    # target an indel of the store changes
    _snp_indels = _read_snp_row_indels(_iupac_spans, _needed_keys)
    if _dict_copy is not None:
        haplotype_check, _copied = _dict_copy
        mydict = {k: v for k, v in _copied.items() if k in _needed_keys}
    else:
        mydict, haplotype_check = _load_dict_targeted(sys.argv[2], _needed_keys)
    _dict_keys_read = _needed_keys
    dict_tier_present = True
    print(
        f"Loaded {len(mydict)} SNP dictionary entr(y/ies) for {current_chr} "
        f"(only the positions its targets span); haplotype processing {haplotype_check}"
    )
    if _PREPARE is not None:
        try:
            _pp.write_dict_copy(_PREPARE, haplotype_check, mydict)
        except (TypeError, ValueError, OSError) as _copy_err:
            # no copy: each piece then reads the dictionary itself, as one process does
            print(f"No dictionary copy for the pieces of {current_chr} (each reads the "
                  f"dictionary itself): {_copy_err}")
except Exception as _dict_err:  # keep going with no SNP annotation, never crash here
    print("No dict found (or unreadable) for", current_chr, "-", _dict_err)
if _PREPARE is not None:
    # the pool's once-a-chromosome start-up: the dictionary copy is written (where there
    # is a dictionary); the pieces analyse the lines
    print(f"Prepared the dictionary keys of {current_chr} for the pieces of its post-analysis: "
          f"{os.path.exists(_PREPARE)}")
    sys.exit(0)

# ADDITIVE Tier-0 registry detection (dictless redesign). If a registry exists for
# this chromosome (alongside the dict), open a module-level RegistryReader that
# retrieveFromDict() consults for corrected AF / rsID / metadata. When absent (the
# common case, and any old deploy without tier0_registry) ``myreg`` stays None and
# retrieveFromDict falls through to the byte-identical legacy dict path.
myreg = None
if t0_reg is not None:
    try:
        _reg_paths = _resolve_registry_paths(sys.argv[2], current_chr)
        if _reg_paths is not None:
            myreg = t0_reg.RegistryReader(_reg_paths[0], _reg_paths[1])
            print(
                f"Opened Tier-0 registry for {current_chr} "
                f"({len(myreg)} records) at {_reg_paths[0]}"
            )
    except Exception as _reg_err:  # never break the legacy path on a bad/old registry
        myreg = None
        print("No Tier-0 registry (or unreadable) for", current_chr, "-", _reg_err)

# ADDITIVE Tier-1 genotype-tier detection (dictless redesign, Phase 2). If a
# genotype store exists for this chromosome (alongside the dict / registry), open a
# module-level GenotypeReader that retrieveFromDict() consults to reconstruct the
# Samples column WITHOUT the per-sample dict (true dictless: Tier-0 registry +
# genotype tier, NO dict). When absent (the common case, and any old deploy without
# tier1_genotypes) ``mygt`` stays None and the Samples column comes from the dict
# (legacy/augment path) unchanged. This open is GUARDED exactly like the registry:
# import failure / missing files / open error -> mygt=None, never break the legacy
# or registry paths.
mygt = None
if t1_gt is not None:
    try:
        _gt_paths = _resolve_genotype_paths(sys.argv[2], current_chr)
        if _gt_paths is not None:
            mygt = t1_gt.GenotypeReader(_gt_paths[0], _gt_paths[1])
            print(
                f"Opened Tier-1 genotype store for {current_chr} "
                f"({len(mygt)} records) at {_gt_paths[0]}"
            )
    except Exception as _gt_err:  # never break legacy/registry on a bad/old store
        mygt = None
        print("No Tier-1 genotype store (or unreadable) for", current_chr, "-", _gt_err)

# Registry-only install (#136): Tier-0 registry present, but NEITHER a per-sample
# dict NOR a genotype tier (e.g. `download --no-genotypes`). Here every variant
# carrier list is empty, so the variant finalizer's `len(samples) > 0` guard would
# DROP the off-target site entirely. Detect the mode once so that finalizer can
# instead emit a DEGRADED row (Samples = "NA") -- the site + creating-variant
# rsID/AF are still surfaced, just without per-sample resolution. This is False on
# every other install (legacy: myreg None; registry+dict: dict_tier_present;
# dictless-with-genotypes: mygt set), so those paths stay byte-identical.
# An AGGREGATE registry (aggregation == "info_af", e.g. the sites-only "mega"
# all-source panel) carries per-dataset AF but NO per-sample data. build-index-only
# still emits a genotype-LESS SNP dict for it (variant positions, empty Samples), so
# ``dict_tier_present`` is True even though that dict cannot resolve carriers. Treat
# such a registry as registry-only regardless of the dict, so variant off-targets are
# emitted with AF from the registry (Samples = NA) instead of being dropped by the
# dict path. Genotyped registries ("carriers"/"panel") are unaffected.
_aggregate_registry = (
    myreg is not None
    and getattr(myreg, "manifest", {}).get("aggregation") == "info_af"
)
registry_only_mode = (myreg is not None) and (mygt is None) and (
    (not dict_tier_present) or _aggregate_registry
)
if registry_only_mode:
    print(
        f"Registry-only install for {current_chr}: emitting variant off-targets "
        f"with degraded (NA) Samples -- no genotype tier to resolve carriers"
        f"{' (aggregate info_af registry; sample-less dict ignored)' if _aggregate_registry else ''}."
    )
_sites_only_registry = registry_only_mode and (
    _aggregate_registry or getattr(myreg, "manifest", {}).get("data_type") == "sites-only"
)
# A sites-only dataset has no genotypes for a per-sample search to resolve: its rows are
# the population-level path's whatever the search's mode (each dataset of a search has a
# post-analysis of its own). On the enumeration of the per-sample path, which joins
# variants only through shared carriers, it lost its multi-variant worst cases: whole
# sites and higher scores, in a search beside a genotyped dataset, where the mode is
# per-sample by default, too.
if _sites_only_registry and _twopass_emit is not None:
    if not _FAST_MODE:
        print(f"Sites-only dataset on {current_chr}: population-level post-analysis.")
    _FAST_MODE = True
# 2.10.0: no carrier to take off a SNP row without genotypes, nor in a population-level
# post-analysis (its rows are worst-case composites)
if registry_only_mode or _FAST_MODE:
    _snp_indels = None

# check PAM position and relative coordinates on targets
pam_at_beginning = False
line = inPAMfile.read().strip()
pam = line.split(" ")[0]
len_pam = int(line.split(" ")[1])
guide_len = len(pam) - len_pam
pos_beg = 0
pos_end = None
pam_begin = 0
pam_end = len_pam * (-1)
if len_pam < 0:
    guide_len = len(pam) + len_pam
    pam = pam[: (len_pam * (-1))]
    len_pam = len_pam * (-1)
    pos_beg = len_pam
    pos_end = None
    pam_begin = 0
    pam_end = len_pam
    pam_at_beginning = True
else:
    pam = pam[(len_pam * (-1)) :]
    pos_beg = 0
    pos_end = len_pam * (-1)
    pam_begin = len_pam * (-1)
    pam_end = None

# start time counter
global_start = time.time()

# open mm and pam scores matrices for CFD (clean-room JSON tables)
mm_scores, pam_scores = _cfd_tables()

# if conditions, execute score (guidelen==20,pamlen==3,pam_at_beginning==FALSE)
do_scores = True
if len_pam != 3 or guide_len != 20 or pam_at_beginning:
    # sys.stderr.write('CFD SCORE IS NOT CALCULATED WITH GUIDES LENGTH != 20 OR PAM LENGTH !=3 OR UPSTREAM PAM')
    do_scores = False

# START TARGET PROCESSING

# keep track of current analyzed cluster (necessary to check if the cluster is terminated)
# current_guide_chr_pos_direction = ''
# count_cluster_dimension = 0

# skip header
inTarget.readline()

_BEST_HEADER = (
    "#Bulge_type\tcrRNA\tDNA\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches"
    "\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF"
    "\tSNP\tReference\tCFD_ref\tCFD\t#Seq_in_cluster")


def _write_scored(rows, lines):
    """Score a batch of rows and write them: CFD to the CFD and fewest-edits files,
    CRISPR-Bulge to its own; in a piece, the CRISPR-Bulge rows go unscored to
    <out>.cbulge_rows.jsonl, each with its input line (``lines``), for the merge."""
    if _PIECE:
        for target in rows:
            t = preprocess_CFD_score(target.copy())
            # remove count of tmp_mms
            t.pop(-2)
            cfd_best.write("\t".join(t) + "\t" + str(0) + "\n")
            mmblg_best.write("\t".join(t) + "\t" + str(0) + "\n")
        for ln, target in zip(lines, rows):
            cbulge_rows_out.write(json.dumps([ln, target]) + "\n")
        return
    clusters_with_scores = calculate_scores(rows)
    for count, cluster in enumerate(clusters_with_scores):
        for target in cluster:
            if count == 0:  # CFD target
                # remove count of tmp_mms
                target.pop(-2)
                # save CFD targets
                cfd_best.write("\t".join(target) + "\t" + str(0) + "\n")
                # save mm-bul targets
                mmblg_best.write("\t".join(target) + "\t" + str(0) + "\n")
            if count == 1:  # CRISPR-Bulge target
                # remove count of tmp_mms
                target.pop(-2)
                # save CRISPR-Bulge targets
                crispr_bulge_best.write("\t".join(target) + "\t" + str(0) + "\n")


# list with clusterized targets in list format (contains ref seq and all other alternative targets)
cluster_to_save = list()
# the input line of each of its rows (a piece hands it to the merge with the row)
cluster_lines = list()
line_no = 0
# read lines from target file
for line in inTarget:
    line_no += 1
    if _RANGE is not None and not _RANGE[0] <= line_no <= _RANGE[1]:
        continue  # another piece's line
    rows_before = len(cluster_to_save)
    # split target into list
    split = line.strip().split("\t")
    # sgRNA sequence (with bulges and PAM)
    guide = split[1]
    # found target on DNA (with bulges, mismatches and PAM)
    target = split[2]
    guide_no_bulge = split[1].replace("-", "")
    guide_no_pam = guide[pos_beg:pos_end]
    # a four-allele position (Q) in the window: listed for the rows' flag
    four_allele = "Q" in target or "q" in target
    if four_allele:
        _note_four_allele(split)

    # check if targets cointains IUPAC nucleotide
    decomposed = any((c in iupac_nucleotides) for c in target)
    if decomposed:
        # the high-variant-density BED reads the raw target's letters, before the
        # pre-check or the K-skip decide anything
        _record_dense_window(split)
        _skipped_path = _filter_raw_target(split, guide_no_pam)
        if _skipped_path is None:
            iupac_decomposition(split, guide_no_bulge, guide_no_pam, cluster_to_save)
        else:
            _emit_reference_only(split, guide_no_pam, _skipped_path, cluster_to_save)
    else:
        # process_iupac = False
        # append to respect file format for post analysis
        # null ref sequence
        split.append("n")
        # specific value to represent a ref target to avoid recount score
        split.append(55)
        # count of mm_bul for ref sequence in case of alternative target
        split.append(0)
        cluster_to_save.append(split)
    cluster_lines.extend([line_no] * (len(cluster_to_save) - rows_before))

    if len(cluster_to_save) >= _cbr.BATCH_ROWS:
        # after reading 100k lines from file and creating the cluster, start processing it
        _write_scored(cluster_to_save, cluster_lines)
        cluster_to_save = list()
        cluster_lines = list()

# the rest of the rows (none: nothing to score)
if len(cluster_to_save):
    _write_scored(cluster_to_save, cluster_lines)

cfd_best.close()
mmblg_best.close()
if crispr_bulge_best is not None:
    crispr_bulge_best.close()
if cbulge_rows_out is not None:
    cbulge_rows_out.close()

# rewrite header file
os.system(
    "sed -i '1s/.*/" + _BEST_HEADER + "/' "
    + outputFile
    + ".bestCFD.txt"
)
os.system(
    "sed -i '1s/.*/" + _BEST_HEADER + "/' "
    + outputFile
    + ".bestmmblg.txt"
)
if not _PIECE:
    os.system(
        "sed -i '1s/.*/" + _BEST_HEADER + "/' "
        + outputFile
        + ".bestCRISPR_BULGE.txt"
    )
else:
    # the merge's: how to score the CRISPR-Bulge rows, and what the notes at the end of the
    # chromosome are written from
    with open(outputFile + ".piece.json", "w") as _fh:
        json.dump({"do_scores": do_scores, "lines": line_no, "chrom": current_chr,
                   "notes": {"counts": _note_counts(), "precheck_on": _PRECHECK,
                             "fast_mode": _FAST_MODE, "max_degeneracy": MAX_DEGENERACY,
                             "iupac_cap": IUPAC_CAP}}, _fh)

# cfd dataframe write
cfd_dataframe = pd.DataFrame.from_dict(cfd_for_graph)
cfd_dataframe.to_csv(outputFile + ".CFDGraph.txt", sep="\t", index=False)

# ADDITIVE + guarded + gated-on-myreg: companion population-summary TSV.
_write_population_summary_companion()
# ADDITIVE + guarded + gated-on-mygt: dict-less phase-confirmation companion TSV.
_write_phase_confirmation_companion()
_write_zygosity_companion()
# ADDITIVE + guarded + gated-on-myreg: SNP+SNP co-occurrence companion TSV.
_write_snp_snp_cooc_companion()
# the high-variant-density BED, the four-allele positions, and the notes on dense windows,
# the pre-check or the K-skip, and --max-degeneracy
_write_density_notes()

print("ANALYSIS COMPLETE IN", time.time() - global_start)
