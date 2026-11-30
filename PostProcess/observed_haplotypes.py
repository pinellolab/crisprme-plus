"""Observed-haplotype enumerator for the dict-less multi-variant off-target path
(CRISPRme+ dict-less redesign, sensitivity-first phased/unphased handling).

WHY THIS MODULE EXISTS
----------------------
The legacy ``new_simple_analysis.iupac_decomposition`` decomposes an IUPAC (variant)
off-target window into concrete alt-allele haplotypes by (a) splitting every
genotype on ``"|"`` (which mis-places an UNPHASED ``0/1`` onto BOTH haplotype seeds),
(b) growing a full 2^k combination lattice, (c) taking a SINGLE global phased-vs-
unphased decision (``haplotype_check``) rather than a PER-SAMPLE one, and (d) above
``IUPAC_CAP`` falling back to one greedy representative that UNDER-REPORTS risk.

When a Tier-1 genotype store is present (``mygt is not None``, the true dict-less
install) we can do far better: read the genotypes ONCE per window and enumerate
exactly the DISTINCT haplotypes / variant-sets that occur in at least one REAL
individual, each carrying its EXACT carriers. This module is that enumerator, kept
PURE + SIDE-EFFECT-FREE (no ``sys.argv`` / file I/O at import) so it is unit-testable
in isolation, exactly like ``simple_analysis_registry``. ``new_simple_analysis``
imports it and its dict-less branch drives ``enumerate_observed_haplotypes``.

SEMANTICS (LOCKED DESIGN, sensitivity-first -- never miss a putative region)
----------------------------------------------------------------------------
For each candidate window with k variant positions, for each REAL individual that
carries >= 1 alt in the window:
  * PHASED (its GT strings use ``"|"``) AND all covered positions share a phase set
    (PS id equal, or PS absent => single whole-chromosome block) -> group the alts by
    HAPLOTYPE SLOT; each non-empty slot is one CONFIRMED cis variant-set (a real cis
    haplotype the individual carries).
  * UNPHASED (its GT strings use ``"/"``), OR its alleles span DIFFERENT phase sets,
    OR its genotypes mix phased/unphased across the window -> collapse the
    individual's ENTIRE diploid alt collection into ONE PUTATIVE variant-set (phase
    unconfirmed, but NEVER dropped, NEVER split onto two seeds).
Then dedup across individuals into DISTINCT observed variant-sets, union carriers per
set, and mark a set CONFIRMED iff EVERY contributing (individual, path) reached it via
a phased same-PS cis path -- else PUTATIVE (a set reachable both ways is PUTATIVE, the
conservative choice). Cross-individual chimeras (allele combinations no single
individual carries) are EXCLUDED by construction: a variant-set key only exists if a
real sample produced exactly it. The output size is therefore bounded by the number of
DISTINCT observed sets -- at most ~ploidy * n_carriers -- NOT 2^k.

MULTIALLELIC POSITIONS (CRISPRitz 2.10.0 codes every ALT of a split site)
-------------------------------------------------------------------------
The tiers store one (pos, alt) record per alt, and a position can hold two or three of
them. The caller hands each column's genotypes already read against each alt's own
allele index (``site_alleles.per_alt_entries``: "1" holds that alt, also for a record
that listed several ALTs on one VCF line, whose raw "1|2" becomes "1|0" under the first
alt and "0|1" under the second), so ``alt_index`` is "1" there. Two rules keep a set to
one alt per column:
  * a phased sample whose slot holds two alts of one column (split records phased one
    by one: 672 sample-positions on chr22 of HGDP + 1000 Genomes, e.g. NA18869 0|1 under
    G and 0|1 under T at chr22:10,661,629) is no haplotype there: it takes the PUTATIVE
    branch, as an unphased sample does, and is a carrier of {G} and of {T};
  * the PUTATIVE branch's combinations, the union fallback above ``max_putative``
    included, take at most one alt of a column.
The phase label is per set, so a set such a sample shares reads PUTATIVE for all its
carriers. The union fallback is one union per choice of alt at the columns where the
sample carries two or three, while that makes at most ``max_unions``; past that it is
one union, with the alt ``choose`` picks at each such column (new_simple_analysis: the
one nearest the guide). Uncapped, k such columns gave 2^k or more unions: NA19042
carries two or three alts at 16 positions of one 26-bp IGL window of HGDP + 1000
Genomes (chr22:22,881,180-22,881,205), which gave 8.5 million sets and needed 90 GB.

STDLIB ONLY. ``population_summary`` is imported for ``parse_haplotypes`` /
``_token_is_alt`` ONLY (one source of truth for allele-slot math); that import is
guarded at the single call site in ``new_simple_analysis`` so an old deploy without it
cannot break the legacy path (the dict-less branch is simply not taken).
"""

from __future__ import annotations

import collections
import itertools

CONFIRMED = "CONFIRMED"
PUTATIVE = "PUTATIVE"
# A ``slot_filter``'s verdicts on a carrier's haplotype (see _per_sample_variant_sets):
# it has the target (KEEP), it does not (DROP), or it cannot be told and stays, PUTATIVE.
KEEP = "KEEP"
DROP = "DROP"


class ObservedHaplotype(object):
    """One distinct variant-set observed in >= 1 real individual within a window.

    Fields:
      variant_set : frozenset[(pos_c:int, alt:str)] -- the ambiguity-column index
                    ``pos_c`` (0-based within the ungapped replaceTarget) paired with
                    the alt base applied there. Keys the dedup, so it is order- and
                    duplicate-independent.
      carriers    : set[str] -- the EXACT sample ids that carry this set (fixes the
                    Samples column and, downstream, the AF).
      phase_state : CONFIRMED (every carrier reached it via a phased same-PS cis path)
                    or PUTATIVE (>= 1 carrier reached it unphased / cross-PS).
      seq         : list[char] -- refSeq (pre-revert) with each (pos_c, alt) applied,
                    mirroring the legacy ``listReplaceTarget`` construction so it drops
                    straight into the existing finalization block.
      info        : list[[rsID, AF, snp_info]] per applied (pos_c, alt), in ascending
                    pos_c order (the legacy per-position info-row shape).
    """

    __slots__ = ("variant_set", "carriers", "phase_state", "seq", "info",
                 "carrier_slots")

    def __init__(self, variant_set, carriers, phase_state, seq, info,
                 carrier_slots=None):
        self.variant_set = variant_set
        self.carriers = carriers
        self.phase_state = phase_state
        self.seq = seq
        self.info = info
        # ``{sample: copies}`` for a CONFIRMED (phase-resolved) set: 2 is homozygous for
        # this haplotype, 1 heterozygous. Empty on a PUTATIVE set, where the haplotypes
        # are not resolved and a copy count would be an invention. Additive: ``carriers``
        # is unchanged and every existing consumer reads it exactly as before.
        self.carrier_slots = carrier_slots or {}

    def __repr__(self):
        return ("ObservedHaplotype(vset=%r, carriers=%r, phase=%s)"
                % (sorted(self.variant_set), sorted(self.carriers),
                   self.phase_state))


def _gt_is_phased(gt):
    """True iff a genotype string says which haplotype holds its alleles: a PHASED call
    (uses '|'), or a HAPLOID one (a single allele token, e.g. a male chrX call), whose
    one allele is on its one haplotype -- so the sample's variants in a window are cis by
    construction, and a variant that breaks the target takes that haplotype off (F2).
    False for an unphased call ('/') and for a missing one ('.': no allele to place), both
    of which stay unconfirmed-phase (PUTATIVE)."""
    if gt is None:
        return False
    if "|" in gt:
        return True
    if "/" in gt:
        return False
    return gt.strip() not in ("", ".")


def _per_sample_variant_sets(positions, parse_haplotypes, ploidy_of, chrom,
                             max_putative=-1, max_unions=16, choose=None,
                             slot_filter=None):
    """Build each real individual's per-phase-set cis variant-set(s) for the window.

    Args:
      positions: list of column descriptors, one per IUPAC/variant column, each a dict
        with keys:
          "pos_c"       : 0-based ambiguity-column index within replaceTarget.
          "alts"        : list of the column's alt bases (alignment index i).
          "carrier_gts" : list (index i) of {sample_id: gt_string} for that alt.
          "alt_index"   : list (index i) of the resolved alt-index token per alt.
          "ps"          : list (index i) of {sample_id: ps_id} phase-set maps, or
                          None when PS is not stored (single-block assumption).
      parse_haplotypes: ``population_summary.parse_haplotypes`` (allele-slot split).
      ploidy_of: callable(sample_id, sex) -> ploidy (0/1/2). ``sex`` is unknown here
        (the enumerator has no per-sample sex axis at this layer) so we pass None; the
        autosomal model returns 2 regardless, and chrX/Y refinements are a documented
        follow-up (they only shrink slots, never invent carriers).
      chrom: chromosome name (unused today; accepted for a future PS/sex axis).
      max_putative: above this many variants (-1: no cap), a PUTATIVE sample's sets
        are its union (``CRISPRME_IUPAC_CAP``).
      max_unions: the most unions a sample gets, one per choice of alt at the columns
        where it carries two or three; past that, one.
      choose: callable(pos_c, alts) -> the alt of ``alts`` (two or three a sample
        carries at column ``pos_c``) that its one union takes; None: the first.
      slot_filter: None, or callable(sample_id, slot, variant_set) -> KEEP, DROP or
        PUTATIVE, asked of each haplotype a sample contributes: ``slot`` is the slot
        index of a phased sample's set, None for a PUTATIVE sample's candidate set.
        DROP takes that haplotype out (it does not have the target's sequence: a SNP
        row's carrier whose haplotype also holds an indel that changes the target);
        PUTATIVE keeps it, its phase no longer CONFIRMED. A set two slots share is kept
        when one of them is (a KEEP before a PUTATIVE). None: every haplotype is kept.

    Returns dict[sample_id -> list of (frozenset[(pos_c, alt)], phase_state)].
    Each sample contributes:
      * one CONFIRMED set per non-empty haplotype slot when ALL its covered columns
        are phased (a haploid call -- a male chrX one -- is its one slot's) AND share a
        phase set AND no slot holds two alts of one column;
      * else PUTATIVE sets: every combination of the variants it carries that takes
        at most one alt of a column (above ``max_putative`` variants, the union of
        everything it carries, one per choice of alt at a column holding two while
        that makes at most ``max_unions``, else one, with the alt ``choose`` picks).
    """
    # 1) Gather, per sample, its (pos_c, alt, slot-tokens, phased?, ps) at each column
    #    it carries. We key alts by (pos_c, alt) so a multiallelic column with two alts
    #    contributes two entries for a "1|2" carrier.
    per_sample = {}  # sid -> list of dicts: {pos_c, alt, toks, phased, ps}
    for col in positions:
        pos_c = col["pos_c"]
        for i, alt in enumerate(col["alts"]):
            alt_index = col["alt_index"][i]
            ps_map = col["ps"][i] if col["ps"] is not None else None
            for sid, gt in col["carrier_gts"][i].items():
                ploidy = ploidy_of(sid, None)
                toks = parse_haplotypes(gt, ploidy)
                phased = _gt_is_phased(gt)
                ps_id = ps_map.get(sid) if ps_map is not None else None
                per_sample.setdefault(sid, []).append({
                    "pos_c": pos_c,
                    "alt": alt,
                    "alt_index": alt_index,
                    "toks": toks,
                    "phased": phased,
                    "ps": ps_id,
                })

    out = {}
    for sid, entries in per_sample.items():
        # PUTATIVE trigger: any column unphased, OR the covered phased columns do not
        # all share ONE phase set. PS absent => a single whole-chromosome block => all
        # phased columns are cis (documented assumption).
        all_phased = all(e["phased"] for e in entries)
        ps_ids = set(e["ps"] for e in entries if e["phased"])
        # Ignore a lone None (no PS tag = single block). A mix of {None, some real PS}
        # or {two real PS} means we cannot prove cis across the window -> PUTATIVE.
        real_ps = set(p for p in ps_ids if p is not None)
        mixed_ps = (len(real_ps) > 1) or (len(real_ps) >= 1 and None in ps_ids)

        slots = None
        if all_phased and not mixed_ps:
            # CONFIRMED: group alts by haplotype slot. A slot h carries (pos_c, alt)
            # iff this sample's token on slot h at that column equals the alt's index.
            slots = {}  # slot -> set[(pos_c, alt)]
            for e in entries:
                toks = e["toks"]
                for h, tok in enumerate(toks):
                    if tok == e["alt_index"]:
                        slots.setdefault(h, set()).add((e["pos_c"], e["alt"]))
            # A slot holding two alts of one column is no haplotype (its split records
            # were phased one by one): the sample is PUTATIVE in this window, as the
            # indel path's resolve_carriers reads such a slot.
            for vset in slots.values():
                if len(set(pos_c for pos_c, _alt in vset)) < len(vset):
                    slots = None
                    break
        if slots is not None:
            state_of = {}  # set -> its phase state, in first-seen slot order
            copies_of = {}  # set -> HOW MANY of this sample's slots hold it
            for h, vset in slots.items():
                if not vset:
                    continue
                key = frozenset(vset)
                verdict = KEEP if slot_filter is None else slot_filter(sid, h, key)
                if verdict == DROP:
                    continue  # this slot does not have the set's target
                state = CONFIRMED if verdict == KEEP else PUTATIVE
                if state_of.get(key) != CONFIRMED:
                    state_of[key] = state  # two identical slots (hom) => one set
                # ...AND HOW MANY THEY WERE. Collapsing to one set is right -- it IS
                # one haplotype -- but the count is the zygosity, and dropping it here
                # is why every search sidecar reports "unknown" while extract-flanks,
                # which keeps its own sample:slot list, can tell you. Two slots holding
                # the same set is homozygous FOR THAT HAPLOTYPE. A dropped slot is not
                # counted: it does not carry the set.
                copies_of[key] = copies_of.get(key, 0) + 1
            sets = [(k, st, copies_of.get(k, 0)) for k, st in state_of.items()]
            if sets:
                out[sid] = sets
            # A phased sample with no slot actually carrying an alt (all ref/missing)
            # contributes nothing -- it is not a carrier of any set.
        else:
            # PUTATIVE: the sample is unphased (or its phased columns span >1 phase set),
            # so the cis/trans phasing of its carried variants is UNKNOWN. Emit EVERY
            # non-empty SUBSET of the variants it carries as a candidate cis haplotype --
            # any subset could be the sample's true haplotype, and a variant that BREAKS a
            # target (e.g. one that disrupts the PAM) MUST be droppable, so the maximal
            # union alone is NOT sufficient (it hides a valid sub-combination off-target
            # that needs a reference allele at a het column). The downstream finalize
            # mm/PAM gates prune out-of-budget / PAM-invalid subsets, and
            # enumerate_observed_haplotypes dedups subsets shared across samples. These are
            # the sample's OWN variants only -- never cross-individual chimeras.
            # GUARD: a sample carrying more than ``max_putative`` variants in the window
            # falls back to the union (the 2^k blow-up is confined to that one sample; a
            # dense window is already surfaced to the high-variant-density BED upstream).
            # A haplotype holds one allele of a position, so no candidate takes two alts
            # of one column (a 1/2 heterozygote, or a phased slot holding two): the
            # combinations choose, per column, nothing or one of the alts carried there,
            # and the union is one per choice of alt at a column holding two, while that
            # makes at most ``max_unions``; past that, one union, with the alt ``choose``
            # picks at each such column (k such columns make 2^k unions or more).
            carried = sorted(set(
                (e["pos_c"], e["alt"]) for e in entries
                if any(tok == e["alt_index"] for tok in e["toks"])
            ))
            if carried:
                by_col = {}
                for pos_c, alt in carried:
                    by_col.setdefault(pos_c, []).append(alt)
                cols = sorted(by_col)
                if max_putative >= 0 and len(carried) > max_putative:
                    choices = [by_col[c] for c in cols]
                    n_unions = 1
                    for alts in choices:
                        n_unions *= len(alts)
                    if n_unions > max_unions:
                        choices = [
                            alts if len(alts) == 1
                            else [choose(c, alts) if choose is not None else alts[0]]
                            for c, alts in zip(cols, choices)
                        ]
                    cands = [frozenset(zip(cols, choice))
                             for choice in itertools.product(*choices)]
                else:
                    cands = [
                        frozenset((c, a) for c, a in zip(cols, choice) if a is not None)
                        for choice in itertools.product(*([None] + by_col[c] for c in cols))
                        if any(a is not None for a in choice)
                    ]
                if slot_filter is not None:
                    cands = [c for c in cands if slot_filter(sid, None, c) != DROP]
                if cands:
                    # copies=None: an unphased sample's haplotypes are NOT resolved,
                    # so "how many copies of THIS haplotype" has no answer. Its whole
                    # diploid alt collection is one collapsed PUTATIVE set. (Zygosity
                    # per VARIANT is still knowable from a 1/1 call -- that is a fact
                    # about a variant, not about a haplotype, and is not this.)
                    out[sid] = [(c, PUTATIVE, None) for c in cands]
    return out


def enumerate_observed_haplotypes(positions, refSeq, parse_haplotypes, ploidy_of,
                                  chrom, max_putative=-1, max_unions=16, choose=None,
                                  slot_filter=None):
    """Enumerate the DISTINCT observed haplotypes for one candidate window.

    Args:
      positions: see ``_per_sample_variant_sets``. Each column also carries per-alt
        ``info`` = [rsID, AF, snp_info] used to build the emitted info rows.
      refSeq: the pre-revert reference window (str), len == len(replaceTarget). Each
        ObservedHaplotype.seq is a list(refSeq) copy with its (pos_c, alt) applied.
      parse_haplotypes, ploidy_of, chrom, max_putative, max_unions, choose, slot_filter:
        as in ``_per_sample_variant_sets``.

    Returns list[ObservedHaplotype], one per distinct observed variant-set, carriers
    unioned across samples, phase_state downgraded to PUTATIVE if ANY contributor was
    unphased / cross-PS. EXCLUDES cross-individual chimeras (a set only exists if a
    real sample produced exactly it). Deterministic order: sorted by the set's sorted
    (pos_c, alt) tuple so the emitted rows are reproducible.
    """
    # Per-(pos_c, alt) info lookup so each haplotype's info rows are built in ascending
    # pos_c order regardless of which sample produced the set.
    info_of = {}
    for col in positions:
        pos_c = col["pos_c"]
        for i, alt in enumerate(col["alts"]):
            info_of[(pos_c, alt)] = col["info"][i]

    per_sample = _per_sample_variant_sets(positions, parse_haplotypes, ploidy_of,
                                          chrom, max_putative=max_putative,
                                          max_unions=max_unions, choose=choose,
                                          slot_filter=slot_filter)

    # Dedup: variant_set -> {carriers:set, hits:Counter, confirmed_all:bool}. A set is
    # CONFIRMED only if EVERY contributing (sample, path) was CONFIRMED cis.
    #
    # ZYGOSITY IS COUNTED HERE, BECAUSE HERE IS WHERE IT WAS BEING LOST. The loop below
    # runs once per HAPLOTYPE SLOT, so a sample carrying the same set on both of its
    # copies arrives twice -- and ``carriers`` is a set, which silently folds the two
    # into one. The pipeline therefore computed homozygosity and discarded it on this
    # line, which is why only extract-flanks (keeping its own sample:slot list) could
    # report it and every search sidecar said "unknown".
    #
    # ``carriers`` keeps its type and every existing consumer is untouched; ``hits`` is
    # an additive sibling, the same pattern read_panel_meta uses beside read_panel.
    #
    # WHAT A COUNT OF 2 MEANS, AND ONLY FOR A PHASED SAMPLE. A phased sample reaching
    # this set on both slots really does carry it twice: homozygous FOR THIS HAPLOTYPE.
    # An UNPHASED sample contributes its whole diploid alt collection as ONE collapsed
    # PUTATIVE set (see the module docstring), so it arrives once however many copies it
    # has -- its haplotypes are not resolved and cannot be, which is correct and is why
    # nothing here infers zygosity from a PUTATIVE set. Zygosity per VARIANT is still
    # knowable unphased (1/1 is homozygous without phasing) but that is a statement
    # about a variant, not about a haplotype, and this structure is per haplotype.
    dedup = {}
    for sid, sets in per_sample.items():
        for vset, phase_state, copies in sets:
            slot = dedup.get(vset)
            if slot is None:
                slot = {"carriers": set(), "hits": {}, "confirmed_all": True}
                dedup[vset] = slot
            slot["carriers"].add(sid)
            if copies:
                # Resolved: this sample holds the haplotype on `copies` of its slots.
                slot["hits"][sid] = max(slot["hits"].get(sid, 0), copies)
            if phase_state != CONFIRMED:
                slot["confirmed_all"] = False

    out = []
    for vset in sorted(dedup, key=lambda s: sorted(s)):
        slot = dedup[vset]
        seq = list(refSeq)
        info = []
        for (pos_c, alt) in sorted(vset):
            if pos_c < len(seq):
                seq[pos_c] = alt
            info.append(list(info_of.get((pos_c, alt), [".", "0", "."])))
        phase_state = CONFIRMED if slot["confirmed_all"] else PUTATIVE
        out.append(ObservedHaplotype(
            variant_set=vset,
            carriers=set(slot["carriers"]),
            phase_state=phase_state,
            seq=seq,
            info=info,
            # Only for a CONFIRMED set: on a PUTATIVE one the haplotypes are not
            # resolved, so a per-copy count would be an invention rather than a
            # measurement. An unphased panel therefore reports no zygosity HERE, which
            # is the honest answer -- its zygosity is a fact about variants, not about
            # haplotypes nobody could phase.
            carrier_slots=(dict(slot["hits"]) if phase_state == CONFIRMED else {}),
        ))
    return out
