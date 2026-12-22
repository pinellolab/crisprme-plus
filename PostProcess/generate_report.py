#!/usr/bin/env python
"""Self-contained, shareable CRISPRme off-target report (v2.4 -- IND briefing book).

Given a CRISPRme result folder (or a bare ``*integrated_results.tsv``), this
module produces a single, easily-transferable ZIP::

    <jobid>_report.zip
      report.html                 # self-contained: base64 PNG plots, inline
                                   #   top-1000 table, inline CSS, opens offline
      integrated_results.tsv.gz   # the full RAW results (all 85 columns), the
                                   #   HTML links to it with a RELATIVE href
      top1000.tsv                 # the top-1000-by-CFD rows shown in the table,
                                   #   CURATED columns, its own RELATIVE link
      panel_top100.tsv            # the hybrid worst-case top-100 validation
                                   #   panel (section 4), CURATED columns
      cfd_ge_0.50.tsv ...         # per-tier subsets (CFD>=0.5/0.2/0.05,
      mmb_le_1.tsv ...            #   mm+b<=1/2/3/4, variant_created), each in
      variant_created.tsv         #   CURATED columns, only when non-empty

Curated columns (report v2.4)
-----------------------------
ONE curated, readable, Excel-ready column set (``CURATED_COLUMNS``) is shared by
BOTH the in-report top-1000 table AND every exported download file (top1000.tsv,
panel_top100.tsv, and every per-tier TSV). It carries the ranking columns PLUS
the annotation columns (gene, distance, GENCODE, ENCODE, DHS). Columns are
resolved BY NAME from the highest_CFD projection; a missing source degrades to
``-``. The complete raw 85-column dump stays as integrated_results.tsv.gz.

The report is a portable *digest* of the full interactive CRISPRme website
result (personal risk cards, etc. stay in the website). It is meant for a
collaborator preparing an IND briefing book -- e.g. designing a targeted-NGS
rhAMP-Seq confirmation panel from the predicted off-targets (Saha lab, TRAC
guide, SpCas9 NRG).

Report structure (top -> bottom)
--------------------------------
1. HEADER + GLOBAL SUMMARY: mirrors the web result-page top table. Left card:
   gRNA (spacer+PAM), nuclease, Aggregated Specificity Score (0-100, from
   ``.<jobid>.acfd_CFD.txt`` if present, else "CFD score not available"). Right:
   the "Off-targets by Mismatch (MM) and Bulge (B)" matrix, grouped REFERENCE vs
   VARIANT, then by bulge count, columns Total + 0MM..<mm>MM.
2. KEY GRAPHICAL REPORT: the CRISPRme-paper ref/alt scatter (site index log-x vs
   score, red REF / blue ALT points sized by allele frequency, ref->alt arrows,
   top site rsID-annotated), in up to FOUR panels: by CFD, by variant effect
   (CFD ALT-REF delta), by CRISPR-Bulge, and by variant effect (CRISPR-Bulge ALT-REF delta).
   The two CRISPR-Bulge panels appear only when CRISPR-Bulge was computed -> 4 panels with
   CRISPR-Bulge, 2 without. Sites with mm+b<=1 are not plotted; a caption says how many
   and where they are (top_exclusion_note).
3. SIMPLIFIED reference-vs-population plot (v1 single view).
4. RECOMMENDED VALIDATION PANEL: the full threshold table (candidate counts at
   CFD>= {0.5,0.2,0.05}, mm+b<= {1,2,3,4}, variant-created counts) PLUS the
   recommended default panel: HARD-INCLUDE every site with CRISPR-Bulge >= the
   sensitive default (95%-recall benchmark threshold, when computed) OR mm+b<=2 OR CFD>=0.2 at 0 bulges OR CFD>=0.5
   at 1 bulge OR a clean 0-mismatch bulge (a >=2-bulge CFD-only site is kept too but
   DEMOTED to the end, CFD being an uncalibrated over-call there), then FILL to at
   least 100 by worst-case severity across CFD desc / CRISPR-Bulge
   desc (if computed) / mm+b asc (no variant quota). An explicit in-report
   methods note (plain-language, real constants) sits under the panel. The panel
   and each non-empty threshold tier are exported (curated columns) and linked.
5. DOWNLOADS: full RAW integrated_results.tsv.gz + curated top1000.tsv +
   panel_top100.tsv + every non-empty per-tier curated TSV.
6. SCROLLABLE TOP-1000 TABLE (by CFD desc, mm+b<=1 excluded, as a caption above
   it says) in the CURATED columns, including the annotation columns (gene,
   distance, GENCODE, ENCODE, DHS) and CRISPR-Bulge when computed.
7. ANNOTATION LEGEND: plain-language meaning of every annotation column value
   (GENCODE / DHS / ENCODE SCREEN v4 cCREs / COSMIC Cancer Gene Census).
FOOTER (unnumbered): CRISPRme version + provenance stamp + fixed research-only
   disclaimer.

Design goals / robustness posture
---------------------------------
* Pure stdlib + matplotlib + pandas + numpy (the pipeline conda env). No Dash,
  no Jinja, no network. The HTML carries a SINGLE self-contained modal-toggle
  <script> (no external resources, no network, no eval -- it only show/hides the
  per-site observed-haplotype modal) and no external <link>, so it opens with
  ``file://`` on any machine.
* Columns are selected BY NAME from the header (never fixed indices), because
  the dict-less 85-col schema and the dict-based schema differ in column set /
  order. Missing columns (CRISPR-Bulge, per-dataset, annotation on dict-less) are
  optional -- the report degrades, it never crashes.
* ONE canonical partition everywhere: variant-created := Not_found_in_REF=="y";
  reference := the rest; on-target := mm+b==0 (reported separately).
  variant + reference + on-target == total, exactly.
* Every plot/table is wrapped in try/except; a failure inlines a small
  placeholder rather than failing the report (issue-#143 "preserve results").

Runnable both as ``python -m PostProcess.generate_report --result-dir ...`` and
via ``crisprme.py generate-report --result-dir ...``.
"""

from __future__ import annotations

import argparse
import base64
import glob
import gzip
import html
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime

import safe_files  # (PostProcess/: the web pages' reads follow no link: safe_root below)

import matplotlib

# never touch an X server (pipeline convention, CRISPRme_plots.py:21)
matplotlib.use("Agg")

import matplotlib.lines as mlines  # noqa: E402
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from utils import gene_region_class  # noqa: E402  # shared with resultIntegrator + web
import cb_operating_point as cbop  # noqa: E402  # CRISPR-Bulge sensitive operating point (single source of truth)
import window_density as wdens  # noqa: E402  # the hyperdense threshold (single source of truth)

# report-generator version -- bumped here, stamped in the footer provenance line.
REPORT_GENERATOR_VERSION = "2.5"

# --------------------------------------------------------------------------- #
# Recommended-validation-panel thresholds (module-level constants, section 4)
# --------------------------------------------------------------------------- #
CFD_THRESHOLDS = (0.5, 0.2, 0.05)  # tiers bundled as per-threshold downloads
# Headline CFD tiers shown in the Section-4 table: the SAME cut points as the top risk
# card (0.5, 0.2) so the two sections reconcile. The wider 0.05 net stays a bundled
# download (build_tier_frames still uses CFD_THRESHOLDS), surfaced in the panel note.
PANEL_DISPLAY_CFD_THRESHOLDS = (0.5, 0.2)
# The second (ML) score column is produced by the CRISPR-Bulge scorer
# (CRISPRME_SCORER_SELECT). It has its OWN [0,1] scale, so the report's display
# label, tier thresholds, and plot titles for that column are fixed to CRISPR-Bulge.
# The physical integrated_results column is "*_(highest_CRISPR_BULGE)" (index-based).
#
# CRISPR-Bulge cut points (0.5/0.2/0.1): calibrated on Refined_TrueOT (positives
# median 0.36; PR at 0.5=prec .67/rec .40, 0.2=prec .38/rec .55, 0.1=rec .64) --
# graduated + model-relative on its own [0,1] cleavage-probability scale.
# CRISPR-Bulge Section-4 tiers: the >= cut tiers PLUS the sensitive operating point
# added in _crispr_bulge_tier_specs() -- the benchmark 95%-recall threshold
# (cb_operating_point, default CB >= 1.9e-4), consistent with the risk-card sensitive
# row and the panel's selection. The orphan >=0.1 tier was replaced by this sensitive
# default, the point the recommended panel actually keys on (was an ad-hoc "> 0").
CRISPR_BULGE_THRESHOLDS = (0.5, 0.2)


def _set_active_scorer(scorer=None):
    """Retained for call compatibility (build_summary_meta passes .Params 'Scorer').
    CRISPR-Bulge is the sole ML scorer, so this is a no-op."""
    return


def scorer_label():
    """Human-facing label for the second (ML) score column."""
    return "CRISPR-Bulge"


def scorer_thresholds():
    """Tier thresholds for the second (ML) score column (its own [0,1] scale)."""
    return CRISPR_BULGE_THRESHOLDS


def _crispr_bulge_tier_specs():
    """Section-4 CRISPR-Bulge tiers as ``(display_suffix, file_key, predicate)``:
    the ``>=`` cut tiers followed by the sensitive operating point (the point the
    recommended panel keys on; mirrors the risk-card sensitive row). The sensitive
    default is the 95%-recall threshold on the 40-guide held-out benchmark
    (``cb_operating_point``; was the ad-hoc ``> 0``). The file key stays
    ``crispr_bulge_gt0`` for stable download/web identifiers. ``predicate`` maps the
    CRISPR-Bulge score Series -> boolean mask (NaN -> False for N/A sites)."""
    import cb_operating_point as cbop
    thr = cbop.sensitive_threshold()
    specs = [(f"&ge; {t}", f"crispr_bulge_{t:.2f}", (lambda s, t=t: s >= t))
             for t in CRISPR_BULGE_THRESHOLDS]
    specs.append((cbop.sensitive_label_html(), "crispr_bulge_gt0",
                  (lambda s, thr=thr: s >= thr)))
    return specs
MMB_THRESHOLDS = (1, 2, 3, 4)
# threshold-table variant-created CFD floor (kept for the full threshold table)
PANEL_VARIANT_CFD_MIN = 0.05

# --------------------------------------------------------------------------- #
# HYBRID worst-case top-100 panel (section 4).
# --------------------------------------------------------------------------- #
# Over the OFF-TARGET set (on-target mm+b==0 excluded), the panel is built in two
# stages and IS the recommended default validation panel:
#   1. HARD-INCLUDE every site flagged by the sensitive model OR close by sequence OR
#      a high-CFD site (within CFD's defensible reach) OR a pure bulge, i.e.
#      CRISPR-Bulge >= the sensitive default (95%-recall benchmark threshold)  OR
#      mm+bulges <= PANEL_FLOOR_MMB  OR  (CFD >= PANEL_RESCUE_CFD AND bulges == 0)  OR
#      (CFD >= PANEL_HIGH_CFD AND bulges == 1)  OR  (0 mismatches AND >=1 bulge).
#      These RELIABLE hard-includes are always in the panel even if they exceed the
#      cap. A >=2-bulge site high on CFD ALONE is also kept (never dropped -- its risk
#      is unknown, not zero) but DEMOTED: ranked after every reliable site, because
#      CFD at >=2 bulges is an uncalibrated over-call and CRISPR-Bulge is N/A there.
#      The CFD rescue is sensitive off-bulge (CFD >= 0.2 at 0 bulges) but requires HIGH
#      CFD (>= 0.5) on single-bulge sites, where CFD is an extrapolation; >=2-bulge CFD
#      sites are demoted. The pure-bulge floor matters because >=2-bulge off-targets
#      have no ML score (out of the CRISPR-Bulge domain), so a clean bulged site must
#      not be dropped by a missing/low score.
#   2. FILL the remaining slots up to PANEL_CAP by worst-case severity: each site
#      is ranked independently by CFD (desc), CRISPR-Bulge (desc; only when computed),
#      and mm+bulges (asc, fewer = closer = worse); a site's SEVERITY is the BEST
#      (minimum) rank across its available metrics, so a site that is worst by ANY
#      single metric floats up. Ties: CFD desc -> CRISPR-Bulge desc -> mm+b asc.
# There is NO variant-created quota: variant-created sites enter through the same
# floors/ranks as reference sites.
PANEL_CAP = 100  # fill up to at least this many by worst-case severity; every hard-include
                 # below is kept even when the hard-includes already exceed this floor.
PANEL_FLOOR_MMB = 2  # hard-include every off-target with mm+bulges <= this (near-perfect by sequence)
PANEL_RESCUE_CFD = 0.2  # CFD rescue on 0-bulge (mismatch-only) sites: hard-include CFD >= this.
                        # CFD is reliable off-bulge, so the sensitive 0.2 floor applies there.
PANEL_HIGH_CFD = 0.5    # "high CFD" on BULGED sites, where CFD is an extrapolation: a 1-bulge site
                        # this high is RESCUED (hard-included); a >=2-bulge site this high is KEPT but
                        # DEMOTED to the end (uncalibrated, CRISPR-Bulge N/A) -- never silently dropped.
# metrics contributing to the worst-case severity (logical key, direction).
# direction "desc" => higher is worse; "asc" => lower is worse (closer sequence).
PANEL_WORSTCASE_METRICS = (
    ("cfd", "desc"),
    ("crispr_bulge", "desc"),
    ("mmb", "asc"),
)
# bundled worst-case-panel filename (extra download alongside top1000.tsv)
PANEL_TOP100_NAME = "panel_top100.tsv"

# per-tier download files (section 4/5) are plain .tsv unless the curated TSV
# would exceed this size, in which case they are gzipped (.tsv.gz).
TIER_GZIP_BYTES = 2 * 1024 * 1024  # ~2 MB

# Slim-bundle size gate for the observed-haplotypes companion TSV. On a normal run
# this file is tiny and ships in the slim report; on an extreme dense per-sample
# genome-wide search it can reach ~GB, which would bloat the "slim/shareable" report
# (e.g. a 6+1+1 --per-sample GW report ballooning to ~442 MB). When the companion
# exceeds this threshold it is treated like the other bulky full-data files --
# bundled ONLY under --report-full -- while the inline per-site top-1000 modals (both
# scorers) are UNCHANGED. The full TSV always stays in the result directory either
# way. Default ~25 MB; override via the CRISPRME_OH_SLIM_MAX_MB env var (float MB).
OH_SLIM_MAX_BYTES_DEFAULT = 25 * 1024 * 1024  # ~25 MB


def _oh_slim_max_bytes():
    """Resolve the observed-haplotypes slim-bundle size gate (bytes).

    Reads ``CRISPRME_OH_SLIM_MAX_MB`` (float MB) when set and valid; otherwise the
    ~25 MB default. A non-positive / unparseable value falls back to the default so a
    typo never silently drops the companion from every slim report.
    """
    raw = os.environ.get("CRISPRME_OH_SLIM_MAX_MB")
    if raw:
        try:
            mb = float(raw)
            if mb > 0:
                return int(mb * 1024 * 1024)
        except (TypeError, ValueError):
            pass
    return OH_SLIM_MAX_BYTES_DEFAULT

# --------------------------------------------------------------------------- #
# ONE curated column set, shared by the in-report top-1000 table AND every
# exported download file (top1000.tsv, panel_top100.tsv, per-tier tsvs).
# --------------------------------------------------------------------------- #
# Each entry is (display_header, kind) where kind selects the value builder in
# ``curated_row`` / ``build_curated_frame``. Columns are resolved BY NAME from
# the integrated_results header (highest_CFD projection); a column whose source
# is missing degrades to "-" rather than being dropped, so every download and the
# table always carry the same, readable, Excel-ready schema. "rank" and "crispr_bulge"
# are handled specially (rank is 1-based row order; CRISPR-Bulge appears only when
# crispr_bulge_computed()). The full 85-column raw dump stays as integrated_results.tsv.gz.
CURATED_COLUMNS = (
    ("rank", "rank"),
    ("Chromosome", "chrom"),
    ("Position", "pos"),
    ("Strand", "strand"),
    ("Aligned_spacer+PAM", "aligned_spacer"),  # the guide/spacer side of the alignment (bulge cols as '-'); pairs with the two protospacer columns below to read like a pairwise alignment
    ("Aligned_protospacer+PAM_REF", "aligned_ref"),  # the REFERENCE protospacer at this site (variant removed); "-" where the site exists only on the variant allele. Dropped on a run with no variant off-target, where it would only repeat the column below
    ("Aligned_protospacer+PAM", "aligned"),  # ALT with REF fallback
    ("Mismatches", "mm"),
    ("Bulges", "bulges"),
    ("Mismatches+bulges", "mmb"),
    ("Perfect_match", "perfect_match"),  # "Yes" when mm+b==0: a perfect genomic match
    ("CFD", "cfd"),
    ("CFD_ref", "cfd_ref"),  # CFD of the REFERENCE sequence at this site (variant removed)
    ("CRISPR-Bulge", "crispr_bulge"),  # emitted only when crispr_bulge_computed()
    ("CRISPR-Bulge_ref", "crispr_bulge_ref"),  # REF-sequence CRISPR-Bulge; emitted only when crispr_bulge_computed()
    ("REF/ALT_origin", "origin"),
    ("PAM_creation", "pam_creation"),
    ("Variant", "variant"),  # chrom;pos;ref;alt of the variant(s) creating THIS off-target (rsID companion)
    ("Observed", "observed"),  # reference / N cis carriers (--per-sample) / N carriers (pop, 1 variant) / "N carriers (>=1 of K vars, poss. chimera)" (pop, multi-variant union; and a --per-sample _greedy_union row) / observed / putative
    # NAMED "AF", NOT "MAF". It is the ALTERNATE-allele frequency: on a real run 7 of
    # the top-1000 rows exceed 0.5, up to 0.93, which a minor-allele frequency cannot
    # do by definition. observed_haplotypes.tsv already called the same quantity AF, so
    # the two files now agree. RENAMED in 2.10.2 -- a script reading "MAF" off a
    # curated download will KeyError rather than silently read the wrong thing.
    ("AF", "maf"),  # em-dash when blank
    ("Gene", "gene_name"),
    ("Gene_distance_kb", "gene_dist"),
    ("Gene_region", "gene_region"),  # CDS / 5'UTR / 3'UTR / exon / intron / intergenic (collapsed from GENCODE)
    ("GENCODE", "gencode"),
    ("ENCODE", "encode"),
    ("DHS", "dhs"),
    ("COSMIC_cancer_gene", "cosmic"),  # Cancer Gene Census tier/role; "-" when none
    ("IntOGen_cancer_driver", "intogen"),  # IntOGen (CC0) cancer-driver gene; "-" when none
    ("High_complexity_region", "complex_region"),  # TOTAL variants in the surrounding window (NOT this row's variant), its sequences when hyperdense, its four-allele positions
)
# value used when a curated column's source is missing / blank
CURATED_MISSING = "-"

# When True (set via build_report(drop_maf=True) / the --no-maf CLI flag), the MAF
# column is omitted ENTIRELY -- from the curated header, the in-report table, and
# every download file. Use this when a run's allele frequencies are not yet
# finalized (e.g. the Tier-0 AF denominator rebuild is still pending) and showing
# a MAF column would be misleading. Nothing else changes; the raw 85-column dump
# still carries whatever MAF the source TSV had.
_DROP_MAF = False

# Set True for a --per-sample run (meta.search_mode == "per-sample"). It changes how
# the "Observed" cell reads a NAMED carrier roster: under --per-sample the roster is the
# EXACT cis carriers (phased), so we say "N cis carriers"; in the population-level default
# a multi-variant roster is the worst-case UNION of samples carrying >=1 of the window's
# variants (the stacked combination may exist on no single haplotype), so we flag it.
_PER_SAMPLE = False

# Set True when a --per-sample search resolved its datasets without the dict-less tiers,
# every one of them (meta["untiered_all"], from .untiered_datasets and .variant_datasets).
# Their classic per-sample path still reports a window denser than CRISPRME_IUPAC_CAP by
# its greedy worst-case alignment, flagged in High_complexity_region, whose roster is
# every carrier of any allele it takes: such a row reads as it does in a population-level
# report (_greedy_union). No column says which dataset a row comes from, and two datasets
# can name the same samples, so in a search that also has a dataset with the tiers, whose
# dense windows come as their observed haplotypes, flagged there too, no row reads so.
_UNTIERED = False

# False for a search of 2.10.0 or later (_since_2_10): its per-sample post-analysis gives a
# window denser than CRISPRME_IUPAC_CAP on the classic dictionaries as the haplotypes its
# carriers have, as on the tiers, so none of its rows is a greedy alignment (_greedy_union)
# and the texts that say a dense window can be one leave it out. True for an earlier
# search's results.
_GREEDY_DENSE = True


def _since_2_10(gate, version):
    """True for the results of a search of CRISPRme 2.10.0 or later: one that wrote the
    carrier gate's sidecar (``gate``, .carrier_gate.json; in either mode, and since a failed
    gate's says "failed", whatever the gate did), or, where there is none, whose .version.txt
    (``version``, which complete-search writes and a web search does not) says 2.10.0 or
    later. False for an earlier release's, and where neither tells. Both are dot files, as are
    the run's mode and datasets (.search_mode, .untiered_datasets), which the texts this
    decides also need: a copy of the result folder that skips dot files (a glob's) loses them
    all, and reads as a population-level search, which none of those texts concerns."""
    if gate is not None:
        return True
    m = re.match(r"\s*v?(\d+)\.(\d+)", str(version or ""))
    return bool(m) and (int(m.group(1)), int(m.group(2))) >= (2, 10)


# The carrier gate (haplotype_prioritizer.py, run by the search before the report): the tier of
# each row's variant combination, from the run's *_carrier_gate.tsv, keyed by the row's line in
# the integrated results, for the highest-CFD alignment the report shows and the highest
# CRISPR-Bulge one its second ranking takes. A C1 row -- variants each in the panel, which no
# haplotype of it carries together -- and, in a search of a sites-only dataset, a C2 row whose
# variants' frequencies fail the bound (state "below the frequency bound", plan decision D6)
# leave the top-1000 tables, the validation panel and the risk card for a table of their own
# after the top-1000 (they stay in the integrated results); an A or other C2 row keeps its
# place, and the label of its tier is its Observed cell.
GATE_DEMOTED = "C1"
GATE_BELOW_BOUND = ("C2", "below the frequency bound")
_GATE_BLOCKS = (("highest_CFD", "_gate_cfd"), ("highest_CRISPR_BULGE", "_gate_cb"))
GATE_META = ".carrier_gate.json"
UNOBSERVED_NAME = "unobserved_worst_case.tsv"


def load_carrier_gate(result_dir, integrated_tsv, df):
    """(df, gate): ``df`` with the gate's tier and label of each row (columns _gate_cfd_tier,
    _gate_cfd_label, _gate_cb_tier, _gate_cb_label; "" where the gate gave none), and the
    run's .carrier_gate.json (None when the search wrote none: an earlier release, a
    reference-only search) with "used" set when its companion was read. A companion whose
    rows are not this table's (another run's file, an edited table) is not used."""
    folder = result_dir or os.path.dirname(os.path.abspath(integrated_tsv))
    try:
        with open(os.path.join(folder, GATE_META)) as fh:
            gate = json.load(fh)
    except (OSError, ValueError):
        return df, None
    gate["used"] = False
    # "bound": a sites-only dataset checked against the frequency bound alone (no panel)
    if gate.get("status") not in ("run", "bound") or not gate.get("companion"):
        return df, gate
    try:
        chroms = df["Chromosome"].astype(str).tolist()
        starts = df["Start_coordinate_(highest_CFD)"].astype(str).tolist()
    except KeyError:
        return df, gate
    tiers = {block: {} for block, _p in _GATE_BLOCKS}
    labels = {block: {} for block, _p in _GATE_BLOCKS}
    states = {block: {} for block, _p in _GATE_BLOCKS}
    try:
        with open(os.path.join(folder, os.path.basename(gate["companion"]))) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 17 or f[1] not in tiers:
                    continue
                row = int(f[0]) - 1
                if f[1] == "highest_CFD" and not (
                        0 <= row < len(chroms) and chroms[row] == f[3] and starts[row] == f[4]):
                    sys.stderr.write("generate-report: the carrier gate's companion does not "
                                     "match the integrated results; not used\n")
                    return df, gate
                tiers[f[1]][row] = f[7]
                states[f[1]][row] = f[8]
                labels[f[1]][row] = f[16]
    except (OSError, ValueError) as exc:
        sys.stderr.write(f"generate-report: carrier gate companion unavailable: {exc}\n")
        return df, gate
    df = df.copy()
    for block, prefix in _GATE_BLOCKS:
        df[prefix + "_tier"] = [tiers[block].get(i, "") for i in range(len(df))]
        df[prefix + "_state"] = [states[block].get(i, "") for i in range(len(df))]
        df[prefix + "_label"] = [labels[block].get(i, "") for i in range(len(df))]
    gate["used"] = True
    return df, gate


# The phase-confirmation companion the SCAN already writes, merged in this layer.
#
# CONFIRMED means a real phased same-phase-set cis haplotype; PUTATIVE means at least one
# carrier was unphased, cross-phase-set, or in a PS-absent single block. That is the
# real-versus-inferred distinction somebody needs before they trust a haplotype enough to
# order a cell line or design an amplicon against it -- and until now it never reached a
# user: this file wrote "NA" into every Phase cell while the labels sat on disk beside it.
#
# WHY A JOIN AND NOT A COLUMN ON THE ROW. The per-block row is pasted three times into the
# 72-column bestMerge, so a column added at the end of a block lands in the MIDDLE of the
# merged row; and the scorers address the row's tail by negative index (cbulge_rows.py
# t[-2], target[-3]). There is no position in that row that is both scorer-safe and
# merge-safe. Joining here touches nothing upstream, so every byte the search wrote --
# the best files, bestMerge, integrated_results, the sqlite db -- is unchanged.
#
# THE JOIN IS INVERTED ON PURPOSE. The companion is per-chromosome and can reach several
# GB on a genome-wide run, while the rows that need a label are the few thousand this
# report displays. So the SMALL side is indexed and the big side is streamed, keeping only
# keys that were asked for. Memory is the size of the report, not of the run.
_PHASE_GLOB = "*phase_confirmation.tsv"
PHASE_NOT_COMPUTED = "not-computed-on-this-path"
PHASE_NOT_RECORDED = "not-recorded"


def load_phase_labels(folder, coarse):
    """``{key: "CONFIRMED"|"PUTATIVE"}`` for the sites asked for, or ``None``.

    CALL THIS ONCE PER REPORT, NEVER PER SITE. The companions total several GB on a
    genome-wide run; calling it inside the per-site loop re-reads all of them for every
    site, which is quadratic in the worst place possible.

    ``coarse`` is a set of ``(chrom, position)`` pairs -- a cheap pre-filter that bounds
    memory to the rows this report can display, taken from the integrated frame before any
    clustering. Full identity keys are built only for rows that survive it. ``None`` means no
    companion was found at all, which the caller must render as a DIFFERENT state from "a
    companion exists and does not name this row": the first says the run never computed
    phase (an older build, a reference-only search, a path where the dict-less branch did
    not run), the second says it did and this row was not among its rows. Collapsing them
    would be the familiar failure -- a not-measured cell wearing the clothes of a measured
    one.
    """
    try:
        paths = sorted(glob.glob(os.path.join(folder, _PHASE_GLOB)))
    except OSError:
        return None
    if not paths:
        return None
    found = {}
    for path in paths:
        try:
            with open(path) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 7:
                        continue
                    if (f[0].strip(), f[1].strip()) not in coarse:
                        continue        # cheap reject before building a key
                    found[_phase_key(f[0], f[1], f[2], f[3], f[4], f[5])] = f[6].strip()
        except Exception as exc:        # noqa: BLE001 - a companion must never abort a report
            # ANY failure here, not just OSError: a malformed or truncated companion must
            # cost its own labels and nothing else. Letting it propagate would destroy the
            # entire observed-haplotypes bundle and every per-site modal, for a file that
            # is additive by design.
            sys.stderr.write(
                f"generate-report: phase companion {os.path.basename(path)} unreadable "
                f"({exc}); rows it would have labelled fall back to the stated absence\n")
            continue
    return found


def _phase_for(labels, rec):
    """The scan's label for a record, trying every axis that contributed to it.

    ``labels is None`` means the run wrote no companion at all -- a different statement
    from "a companion exists and does not name this row", and both differ from a real
    label. Collapsing any pair of those would turn an absence into a claim.
    """
    if labels is None:
        return PHASE_NOT_COMPUTED
    for key in rec.get("_phase_keys", ()):
        hit = labels.get(key)
        if hit:
            return hit
    return PHASE_NOT_RECORDED


def _phase_key(chrom, pos, direction, crrna, dna, snp):
    """The companion's own identity key, normalised identically on both sides.

    The variant set is put through ``_oh_norm_varset`` on BOTH sides rather than compared
    as written: the same set can be ordered differently between the companion and the
    integrated row, and comparing the raw strings would silently miss those rows -- a join
    that looks like a finding instead of a bug.
    """
    return (str(chrom).strip(), str(pos).strip(), str(direction).strip(),
            str(crrna).strip(), str(dna).strip(), _oh_norm_varset(snp))


def _gate_panels(gate):
    """The panels the gate read, "hg38_HGDP1kGP (4,091 samples, 8,182 haplotypes)", each
    as HTML."""
    out = []
    for p in (gate or {}).get("panels") or []:
        what = f"{int(p.get('samples', 0)):,} samples, {int(p.get('haplotypes', 0)):,} haplotypes"
        if p.get("role") == "oracle":
            what += ", the phased HGDP + 1000 Genomes genotypes"
        if not p.get("indels"):
            what += ", no indel genotypes"
        out.append(f"<code>{_esc(p.get('name'))}</code> ({what})")
    return ", ".join(out)


def _gate_ancestry(gate):
    """The panels' samples by superpopulation, the caveat every tier carries."""
    parts = []
    for p in (gate or {}).get("panels") or []:
        sp = p.get("superpopulations") or {}
        if sp:
            parts.append(", ".join(f"{_esc(k)} {int(n):,}" for k, n in sorted(sp.items())))
    if not parts:
        return ""
    return (" The panel's samples by superpopulation: " + "; ".join(parts) + ". A haplotype "
            "found only in an ancestry with few samples there can be missing from it, so a "
            "C1 or C2 row can be real in a person of that ancestry.")


def render_gate_row(gate):
    """The 'Carrier gate' row of the inputs card (label, HTML), or None when there is
    nothing to say (an earlier release, a per-sample search of genotyped datasets)."""
    if not gate:
        return None
    status = gate.get("status")
    bound = bool(gate.get("frequency_bound"))
    if status == "run" and gate.get("used"):
        c = gate.get("counts") or {}
        same = int(c.get("A_same_score", 0))
        below = int(c.get("C2_below_bound", 0))
        text = (
            ("The variant combination of each row that names no carrier (a sites-only "
             "dataset's; the others name their cis carriers) was checked against the phased "
             "genotypes of " if gate.get("rows") == "no carrier listed" else
             "Each row's variant combination was checked against the phased genotypes of ")
            + _gate_panels(gate) + ". By each row's highest-CFD alignment: "
            f"<strong>A</strong> {int(c.get('A', 0)):,} (two or more variants that one phased "
            "haplotype of the panel carries together"
            + (f", {same:,} of them on a haplotype that reaches the row's CFD without every "
               "variant: the others leave it as it is, so they are not needed for the "
               "row's score" if same else "")
            + f"), <strong>B</strong> "
            f"{int(c.get('B', 0)):,} (one variant), <strong>C1</strong> {int(c.get('C1', 0)):,} "
            "(two or more variants, each in the panel, that none of its haplotypes carries "
            "together and none reaches the row's CFD without; or variants, a single one too, "
            f"every haplotype carrying which has an indel in the target), <strong>C2</strong> "
            f"{int(c.get('C2', 0)):,} (a variant not "
            "in the panel, which then cannot say"
            + (f"; {below:,} of them, of the search's sites-only dataset, below the "
               "frequency bound: the product of the variants' frequencies under 1e-06, or the "
               "rarest under 0.001, ranked after the others as a C1 row is" if bound else "")
            + "). A C1 row is ranked after every other row "
            "in the views ranked by the score of the alignment that is C1: a row whose "
            "highest-CFD alignment is C1 is left out of the top-1000 by CFD, panels (a) and "
            "(b) of Section 2, the validation panel's CFD thresholds and the risk card's CFD "
            "bands; a row whose highest-CRISPR-Bulge alignment is C1 is left out of the "
            "top-1000 by CRISPR-Bulge score, panels (c) and (d), the panel's CRISPR-Bulge "
            "thresholds and the card's CRISPR-Bulge bands (so a row can be in one ranking and "
            "not the other). The panel's totals count them, and they are listed in a table of "
            "their own after the top-1000 (Section 6). "
            + ("A, B and the other C2 rows keep their place" if bound else
               "A, B and C2 rows keep their place")
            + "; the <code>Observed</code> column gives the "
            "tier of a row the gate checked &mdash; a row of two or more variants, and a row "
            "of one whose every carrying haplotype has an indel in the target. A zero says "
            f"little where fewer than "
            f"{float(gate.get('min_expected', 3)):g} panel haplotypes were expected to carry "
            "the variants together if they were independent (&ldquo;too rare to tell&rdquo;). "
            "The gate changes no row: the integrated results are those of the search."
            + _gate_ancestry(gate))
    elif status == "bound" and gate.get("used"):
        c = gate.get("counts") or {}
        below = int(c.get("C2_below_bound", 0))
        text = (
            "No phased panel was read to check the sites-only dataset's variant "
            "combinations against (the phased HGDP + 1000 Genomes genotypes, the genotype "
            "oracle, are read on request: <code>complete-search --prioritize-observed</code>, "
            "or the web form's check box"
            + ("; it was asked for, and is not installed: <code>crisprme.py download --what "
               "genotype-oracle</code>" if gate.get("oracle_missing") else "")
            + "). Each row of two or more variants was checked against the frequency bound "
            "alone, the product of its variants' frequencies at least 1e-06 and the rarest at "
            "least 0.001 (the dataset's own frequencies: on <code>mega</code>, "
            f"<code>AF_max</code>). By each row's highest-CFD alignment: <strong>C2</strong> "
            f"{int(c.get('C2', 0)):,}, <strong>{below:,}</strong> of them below the bound, "
            "which are ranked after every other row in the views ranked by the score of the "
            "alignment that is below it: left out of the top-1000 by CFD, panels (a) and (b) "
            "of Section 2, the validation panel's CFD thresholds and the risk card's CFD "
            "bands (or the same of the CRISPR-Bulge ranking), and listed in a table of their "
            "own after the top-1000 (Section 6); <strong>B</strong> "
            f"{int(c.get('B', 0)):,} (one variant, which some individual carries). The "
            "<code>Observed</code> column gives each row's frequency product and rarest "
            "frequency. A combination below the bound may still be real in a person of an "
            "ancestry the sources sample little; the gate changes no row: the integrated "
            "results are those of the search.")
    elif status == "run" or status == "bound":
        text = ("The gate's table of this search was not read, so the rows are shown "
                "unchecked.")
    elif status == "no-oracle":
        text = ("<code>--prioritize-observed</code> asked to check the sites-only rows against "
                "the phased HGDP + 1000 Genomes genotypes, which are not installed: the rows are "
                "shown unchecked. Install them with <code>crisprme.py download --what "
                "genotype-oracle</code>.")
    elif status == "opt-in":
        text = ("Not run: a sites-only dataset's rows are checked against the phased HGDP + "
                "1000 Genomes genotypes only on request (<code>complete-search "
                "--prioritize-observed</code>, or the web form's check box).")
    elif status == "off":
        text = "Turned off for this search: the rows are shown unchecked."
    elif status == "failed":
        text = ("The carrier gate failed in this search (its log says why): the search's "
                "results are complete, and the rows are shown unchecked.")
    elif status == "untiered":
        text = ("Not run: the search's genotyped datasets have the classic per-sample "
                "dictionaries alone, not the phased genotype store the gate reads "
                "(<code>Dictionaries/genotypes_&lt;vcf&gt;/</code>, which "
                "<code>build-index-only --samplesID</code> writes, and a downloaded index "
                "has), so the rows are shown unchecked.")
    else:
        return None
    return ("Carrier gate", text)


# The sites-only density guard (sites_only_guard.py, run by the post-analysis): of a
# sites-only dataset (the mega), the candidates whose window spells 2^bits sequences or more
# are withheld from the analysis, each chromosome's regions in a BED of this suffix.
GUARD_SUFFIX = ".sites_only_density_guard.bed"
GUARD_BUNDLE = "sites_only_density_guard.bed"


def load_density_guard(result_dir):
    """The sites-only density guard of a run, from its BEDs: {"bits", "datasets":
    {dataset: {"snp": [candidates, withheld], "indel": [...]}}, "regions", "lines": the
    BEDs' region lines}, or None when it wrote none (no sites-only dataset, the guard off,
    a run before CRISPRme 2.10.0)."""
    import sites_only_guard as _sog

    paths = sorted(glob.glob(os.path.join(result_dir, "*" + GUARD_SUFFIX))) \
        if result_dir else []
    if not paths:
        return None
    out = {"bits": None, "datasets": {}, "regions": 0, "lines": []}
    for path in paths:
        head = _sog.read_bed_counts(path)
        if head is None:
            continue
        out["bits"] = head.get("bits")
        kinds = out["datasets"].setdefault(head.get("dataset"), {})
        got = kinds.setdefault(head.get("kind"), [0, 0])
        got[0] += head.get("candidates", 0)
        got[1] += head.get("withheld", 0)
        with open(path) as fh:
            for line in fh:
                if not line.startswith("#") and line.strip():
                    out["lines"].append(line if line.endswith("\n") else line + "\n")
    out["regions"] = len(out["lines"])
    return out if out["datasets"] else None


def render_guard_row(guard, bundle_name=None, gate=None, guard_bits=None):
    """The 'Sites-only density guard' row of the inputs card (label, HTML), or None: a
    search with no sites-only dataset. ``guard`` (load_density_guard); ``gate``, the
    carrier gate's sidecar, whose frequency_bound says the search had a sites-only dataset;
    ``guard_bits``, the run's .Params.txt Sites_only_density_guard (-1: turned off)."""
    if not guard:
        if gate and gate.get("frequency_bound") and str(guard_bits).strip() == "-1":
            return ("Sites-only density guard",
                    "Turned off for this search (<code>--no-sites-only-density-guard</code>): "
                    "every candidate of the sites-only dataset was analysed, its windows of "
                    "2<sup>20</sup> sequences or more included.")
        return None
    parts = []
    for ds in sorted(guard["datasets"]):
        kinds = guard["datasets"][ds]
        said = []
        for kind, what in (("snp", "SNP"), ("indel", "indel")):
            if kind in kinds:
                n, w = kinds[kind]
                said.append(f"{w:,} of {n:,} {what} candidates")
        parts.append(f"of <code>{_esc(ds)}</code>, " + " and ".join(said))
    where = (f"listed in <code>{_esc(bundle_name)}</code>" if bundle_name else
             "listed in the run's <code>*.sites_only_density_guard.bed</code> files")
    return ("Sites-only density guard", (
        "A sites-only dataset has no genotypes to tell which combinations of a window's "
        "alleles anyone carries, and its windows of 2<sup>" + str(guard["bits"])
        + "</sup> sequences or more (the immunoglobulin loci and some tandem repeats, with "
        "every allele coded) match nearly any guide, as combinations of ten variants and "
        "more: their candidates were withheld from the analysis, so no row stands for them "
        "(" + "; ".join(parts) + f"). Their {guard['regions']:,} region(s) are " + where
        + ". The reference rows there, and every row of a genotyped dataset, are reported as "
        "always. <code>complete-search --no-sites-only-density-guard</code> analyses every "
        "candidate."))


def render_unobserved_section(gate, n_demoted, n_cb_only, table_html, download_name,
                              n_shown, n_perfect=0):
    """The table after the top-1000 of the rows the gate ranks after every other one (tier
    C1), or "" when there are none. ``n_perfect``: how many of them are perfect matches,
    which the validation panel and its banner would otherwise have put first."""
    if not gate or not gate.get("used") or not (n_demoted or n_cb_only):
        return ""
    bound = bool(gate.get("frequency_bound"))
    if gate.get("status") == "bound":
        what = ("variant combinations of a sites-only dataset below the frequency bound "
                "(carrier gate, tier C2)")
    elif bound:
        what = ("variant combinations no haplotype of the panel carries (carrier gate, tier "
                "C1), or of a sites-only dataset below the frequency bound (C2)")
    else:
        what = "variant combinations no haplotype of the panel carries (carrier gate, tier C1)"
    head = ('<h3 style="margin:1.4em 0 0.3em 0">Ranked after every other row: '
            + what + "</h3>\n")
    combines = ("combines variants whose frequencies fail the bound"
                if gate.get("status") == "bound" else
                "combines variants none of the panel's haplotypes carries together"
                + (", or variants of a sites-only dataset whose frequencies fail the bound"
                   if bound else ""))
    if not n_demoted:
        return (head + '<p class="caption">No row of the CFD ranking is in this tier. '
                f"{n_cb_only:,} row{' is' if n_cb_only == 1 else 's are'} left out of the "
                "views ranked by CRISPR-Bulge score (its table and panels (c) and (d) of "
                "Section 2): its highest-scoring alignment there " + combines + ".</p>\n")
    dl = (f'<p style="margin:0 0 0.5em"><a class="download" href="{_dl_href(download_name)}" '
          f"download>&#11015; Download all {n_demoted:,} (curated TSV)</a></p>\n"
          if download_name else "")
    shown = (f"the first {n_shown:,} by CFD are shown" if n_shown < n_demoted
             else "sorted by CFD")
    cb = (f" {n_cb_only:,} more row{' keeps its' if n_cb_only == 1 else 's keep their'} place "
          "by CFD, but the views ranked by CRISPR-Bulge score leave "
          f"{'it' if n_cb_only == 1 else 'them'} out: the highest-scoring alignment there "
          + combines + "." if n_cb_only else "")
    perfect = (f" <strong>{n_perfect:,} of them {'is a perfect match' if n_perfect == 1 else 'are perfect matches'}"
               "</strong> (0 mismatches and bulges), which the validation panel would have put "
               "first: a perfect match of variants "
               + ("whose frequencies fail the bound may still be real in a person of an "
                  "ancestry the sources sample little."
                  if gate.get("status") == "bound" else
                  "no panel haplotype carries together may still be real in a person the "
                  "panel does not represent.") if n_perfect else "")
    if gate.get("status") == "bound":
        takes = ("each takes, at its highest-CFD alignment, two or more variants of a "
                 "sites-only dataset, which no phased panel was read to check, whose "
                 "frequencies fail the bound: their product under 1e-06, or the rarest under "
                 "0.001, so that a person carrying them all is not expected among the "
                 "sources' samples. They are the search's worst cases that the frequencies "
                 "do not support: ")
    else:
        takes = ("each takes, at its highest-CFD alignment, variants that each occur in the "
                 "panel but that none of its haplotypes carries together, none of them "
                 "reaching the row's CFD without every variant (or variants, a single one "
                 "too, every haplotype carrying which has an indel in the target), so no "
                 "individual of the panel has its sequence at this score"
                 + ("; or two or more variants of a sites-only dataset, one or more of them "
                    "not in the panel, whose frequencies fail the bound (their product under "
                    "1e-06, or the rarest under 0.001)" if bound else "")
                 + ". They are the search's worst cases that the panel does not show: ")
    return (
        head
        + f'<p class="caption">{n_demoted:,} row{"" if n_demoted == 1 else "s"} ({shown}): '
        + takes + "left out of the views ranked by CFD (the top-1000 by CFD, "
        "panels (a) and (b) of Section 2, the validation panel's CFD thresholds and the risk "
        "card's CFD bands; the panel's totals count them), and kept here and in the "
        "integrated results. A row of this table whose highest-CRISPR-Bulge alignment is not "
        + ("demoted" if bound else "C1")
        + " keeps its place in the views ranked by that score. The site itself can still "
        "have a real off-target with fewer of the variants and a lower score, which a "
        "<code>--per-sample</code> search of a genotyped panel reports as its own row. The "
        + ("<code>Observed</code> column gives each row's frequency product and its rarest "
           "frequency." if gate.get("status") == "bound" else
           "<code>Observed</code> column says what the panel "
           "shows, and how many haplotypes were expected to carry the variants together if "
           "they were independent: where few were (&ldquo;too rare to tell&rdquo;), the zero "
           "says little"
           + ("; of a combination below the frequency bound, its frequency product and "
              "rarest frequency." if bound else "."))
        + perfect + cb + "</p>\n" + dl + table_html)


def gate_demoted(df, prefix="_gate_cfd"):
    """The rows the carrier gate ranks after the others (tier C1, and a C2 one of a
    sites-only search below the frequency bound), by the alignment of ``prefix``
    (_gate_cfd: highest CFD; _gate_cb: highest CRISPR-Bulge)."""
    col = prefix + "_tier"
    if col not in df.columns:
        return pd.Series(False, index=df.index)
    demoted = df[col].eq(GATE_DEMOTED)
    state = prefix + "_state"
    if state in df.columns:
        demoted = demoted | (df[col].eq(GATE_BELOW_BOUND[0])
                             & df[state].eq(GATE_BELOW_BOUND[1]))
    return demoted


def _dense_note(value):
    """True when a High_variant_density_region value flags a window the high-variant-density
    BED lists: a dense one (over CRISPRME_IUPAC_CAP), or a hyperdense one whatever the cap (a
    four-allele position alone flags none)."""
    return not _is_na(value) and str(value).strip().startswith("high_variant_density")


def _greedy_note(value):
    """True when a High_variant_density_region value says its window is reported by a greedy
    worst-case alignment (resultIntegrator, from the BED's greedy column): not one whose
    rows are its carriers' own haplotypes, as a hyperdense window's within the cap."""
    return _dense_note(value) and "greedy worst-case alignment" in str(value)


def _greedy_union(row, cols):
    """True for a row of a --per-sample report whose named roster can be the union of its
    variants' carriers rather than its cis carriers: one flagged in High_complexity_region
    as a dense window's greedy alignment (_greedy_note), when no dataset of the search has
    the dict-less tiers (_UNTIERED), in a search before 2.10.0 (_GREEDY_DENSE), with >=2
    variants and no indel (an indel row is resolved per carrier haplotype in both modes). Its
    Observed cell and its per-site link read as in a population-level report."""
    if not (_PER_SAMPLE and _UNTIERED and _GREEDY_DENSE and "complex_region" in cols
            and "var_genome" in cols):
        return False
    variants = row.get(cols["var_genome"])
    return (_greedy_note(row.get(cols["complex_region"]))
            and _count_variants(variants) >= 2 and not _has_indel(variants))


def _hap_label(n, head=False, greedy=False):
    """Noun for the per-site distinct-combination rows (the "Observed"-cell modal).
    Under --per-sample these are genuinely resolved (phased) OBSERVED haplotypes; in the
    population-level default they are worst-case VARIANT COMBINATIONS enumerated from the
    observed variants (not phased, not confirmed on any one individual's haplotype).
    ``head=True`` adds a worst-case qualifier to the population-level modal heading.
    ``greedy=True`` (the site of a _greedy_union row, whose other rows are the dense
    window's other greedy alignments) gives the population-level noun under --per-sample."""
    if _PER_SAMPLE and not greedy:
        return "observed haplotype" + ("" if n == 1 else "s")
    base = "variant combination" + ("" if n == 1 else "s")
    return (base + " (worst-case)") if head else base


# How the tiers of a dataset without them are got, by the command line and by the web, whose
# user can pass no flag and run no command (FV :342)
_GET_THE_TIERS = (
    "rebuild the index with <code>build-index-only --samplesID</code>, or with Build an index "
    "locally in the web's Settings, or download a prebuilt one (<code>crisprme.py download "
    "--what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP</code>, or Download a prebuilt index "
    "in Settings)"
)


def _untiered_named(untiered):
    """The datasets a search resolved without the dict-less tiers (meta["untiered"], from
    .untiered_datasets), named as each text that qualifies a claim for them names them:
    "<code>a</code>, which has no dict-less tiers" ("have" for two or more)."""
    return (", ".join(f"<code>{_esc(d)}</code>" for d in untiered)
            + f", which {'has' if len(untiered) == 1 else 'have'} no dict-less tiers")

# Annotation curated kinds that are dropped when their source column is absent from
# the run's TSV, so a run without a given annotation (legacy no-COSMIC bundle, a
# dict-less no-annotation run, a non-human genome) does not show an all-"-" column
# that falsely implies the screen was performed. None => keep all (backward-compat);
# build_report sets it to {kind : kind present in cols} for the run.
_ANNOTATION_KINDS = frozenset(
    {"gencode", "gene_region", "encode", "dhs", "cosmic", "intogen", "gene_name", "gene_dist"}
)
_PRESENT_ANN_KINDS = None
# Annotation kinds an assembly-search combined report can carry, and the columns
# they are read from. `gene_name`/`gene_dist` are included since assembly-search
# gained its own `--gene_annotation` (assembly_annotate.add_closest_gene_columns):
# both lists are filtered against the frame's real columns at every use site, so
# a run WITHOUT that flag has no closest-gene columns, nothing enters the pooled
# frame, neither kind resolves, and `_active_columns()` drops Gene /
# Gene_distance_kb exactly as before -- the entry here is inert, not a promise.
_POOLED_ANNOTATION_KINDS = (
    "gencode", "gene_region", "encode", "dhs", "cosmic", "intogen",
    "gene_name", "gene_dist",
)
_POOLED_ANNOTATION_COLS = (
    "Annotation_GENCODE", "Annotation_ENCODE", "Annotation_DHS",
    "Annotation_COSMIC", "Annotation_INTOGEN",
    # Only the two the curated kinds above read. Annotation_closest_gene_ID is
    # deliberately not pooled: no curated column resolves to it, and it is
    # already in the full combined table for anyone who wants it.
    "Annotation_closest_gene_name", "Annotation_closest_gene_distance_(kb)",
)
# Curated columns an assembly-search run can never populate: each describes a
# REF-vs-ALT or allele-frequency property, and assembly-search never runs with a
# --vcf (each haplotype IS the genome). Dropped rather than shown as all-"-".
# NOT including perfect_match: "mm+b == 0" is perfectly meaningful here, it just
# happens to be empty for a guide with no exact match anywhere.
_NO_VARIANT_KINDS = ("origin", "pam_creation", "variant", "maf", "complex_region",
                     # REF-sequence CFD/CRISPR-Bulge only exist on a variant run (they
                     # resolve from CFD_score_REF_* / CRISPR_BULGE_score_REF_*). On an
                     # assembly / reference-only export the pooled frame has no such
                     # columns, so drop them rather than emit two all-"-" columns.
                     "cfd_ref", "crispr_bulge_ref",
                     # same for the REF protospacer column: with no variant there is one
                     # alignment per row, which "Aligned_protospacer+PAM" already shows
                     # (ALT with REF fallback) -- a second column would just repeat it.
                     "aligned_ref")
# assembly_reconcile.LIFT_ONE_END's value, duplicated rather than imported so this
# module stays importable without assembly_reconcile (a light-CI concern)
LIFT_ONE_END_LABEL = "one_end"
_DROP_KINDS = None
# The assembly-only columns THIS RUN has, decided once from the full pooled frame
# and then used by every export. Deciding it per exported table instead would make
# the schema depend on which rows a threshold happened to select -- e.g. a
# copy_loci column present in one export and absent from another.
_ASSEMBLY_EXTRA_ACTIVE = None

# The "Observed" column is meaningful whenever a run has VARIANT off-targets: it
# marks each as present-in->=1-individual (reference = universal; a single variant =
# guaranteed by AF>0; a named-carrier list = exact/CONFIRMED) vs "putative" (a
# multi-variant combination whose cis co-occurrence can't be asserted on a sites-only
# panel). build_report sets this True when the run has any variant off-target; None
# (backward-compat) / False (reference-only run) => the column is dropped.
_HAS_VARIANTS = None


def _active_columns():
    """``CURATED_COLUMNS`` minus MAF (when ``_DROP_MAF``) and minus any annotation
    column whose source is absent from the run (when ``_PRESENT_ANN_KINDS`` is set)."""
    cols = CURATED_COLUMNS
    if _DROP_MAF:
        cols = tuple(c for c in cols if c[1] != "maf")
    if _PRESENT_ANN_KINDS is not None:
        cols = tuple(
            c for c in cols
            if c[1] not in _ANNOTATION_KINDS or c[1] in _PRESENT_ANN_KINDS
        )
    # drop the Observed column on a reference-only run (no variant off-targets), and
    # with it the REF protospacer column: every row of such a run IS the reference, so
    # "Aligned_protospacer+PAM" (ALT with REF fallback) already shows that one alignment
    # and a REF column beside it would be an exact duplicate of it, on every row.
    if _HAS_VARIANTS is False:
        cols = tuple(c for c in cols if c[1] not in ("observed", "aligned_ref"))
    # explicit per-run drop set (assembly-search's variant-only columns)
    if _DROP_KINDS:
        cols = tuple(c for c in cols if c[1] not in _DROP_KINDS)
    return cols

# --------------------------------------------------------------------------- #
# Column-name resolution helpers
# --------------------------------------------------------------------------- #
# The "highest_CFD" projection is the one the report uses (CFD is the primary
# ranking the IND reviewer cares about). We resolve every column by its base
# name against whichever suffixes a given schema uses.
_PROJ = "(highest_CFD)"
_CRISPR_BULGE_PROJ = "(highest_CRISPR_BULGE)"

# base-name -> preferred header suffix list (first match wins)
_COLS = {
    "guide": ["Spacer+PAM"],
    "chrom": ["Chromosome"],
    "pos": [f"Start_coordinate_{_PROJ}", "Start_coordinate"],
    "strand": [f"Strand_{_PROJ}", "Strand"],
    "aln_spacer": [f"Aligned_spacer+PAM_{_PROJ}", "Aligned_spacer+PAM"],
    "aln_ref": [f"Aligned_protospacer+PAM_REF_{_PROJ}", "Aligned_protospacer+PAM_REF"],
    "aln_alt": [f"Aligned_protospacer+PAM_ALT_{_PROJ}", "Aligned_protospacer+PAM_ALT"],
    "pam": [f"PAM_{_PROJ}", "PAM"],
    "mm": [f"Mismatches_{_PROJ}", "Mismatches"],
    "bulges": [f"Bulges_{_PROJ}", "Bulges"],
    "mmb": [f"Mismatches+bulges_{_PROJ}", "Mismatches+bulges"],
    "origin": [f"REF/ALT_origin_{_PROJ}", "REF/ALT_origin"],
    "pam_creation": [f"PAM_creation_{_PROJ}", "PAM_creation"],
    "cfd": [f"CFD_score_{_PROJ}", "CFD_score"],
    "cfd_ref": [f"CFD_score_REF_{_PROJ}"],
    "cfd_alt": [f"CFD_score_ALT_{_PROJ}"],
    "var_genome": [f"Variant_info_genome_{_PROJ}", "Variant_info_genome"],
    "maf": [f"Variant_MAF_{_PROJ}", "Variant_MAF"],
    "rsid": [f"Variant_rsID_{_PROJ}", "Variant_rsID"],
    "samples": [f"Variant_samples_{_PROJ}", "Variant_samples"],
    "not_in_ref": ["Not_found_in_REF"],
    "gene_name": ["Annotation_closest_gene_name"],
    "gene_dist": ["Annotation_closest_gene_distance_(kb)"],
    "gencode": ["Annotation_GENCODE"],
    "gene_region": ["Annotation_GENCODE"],  # derived class; sources the same GENCODE feature-set
    "encode": ["Annotation_ENCODE"],
    "dhs": ["Annotation_DHS"],
    "cosmic": ["Annotation_COSMIC"],
    "intogen": ["Annotation_INTOGEN"],
    "complex_region": ["High_variant_density_region"],
    # CRISPR-Bulge projection (present only when CRISPR-Bulge was computed this run)
    "crispr_bulge": [f"CRISPR_BULGE_score_{_CRISPR_BULGE_PROJ}", "CRISPR_BULGE_score"],
    "crispr_bulge_ref": [f"CRISPR_BULGE_score_REF_{_CRISPR_BULGE_PROJ}"],
    "crispr_bulge_alt": [f"CRISPR_BULGE_score_ALT_{_CRISPR_BULGE_PROJ}"],
    "crispr_bulge_mmb": [f"Mismatches+bulges_{_CRISPR_BULGE_PROJ}"],
    "crispr_bulge_maf": [f"Variant_MAF_{_CRISPR_BULGE_PROJ}"],
    "crispr_bulge_samples": [f"Variant_samples_{_CRISPR_BULGE_PROJ}"],
    "crispr_bulge_rsid": [f"Variant_rsID_{_CRISPR_BULGE_PROJ}"],
}

_NA_TOKENS = {"", "na", "n", ".", "nan", "none", "-1"}


def _resolve(header, keys):
    """Map logical column keys -> actual header names present in the TSV."""
    present = set(header)
    resolved = {}
    for key in keys:
        for candidate in _COLS[key]:
            if candidate in present:
                resolved[key] = candidate
                break
    return resolved


def _is_na(value) -> bool:
    if value is None:
        return True
    try:
        if isinstance(value, float) and np.isnan(value):
            return True
    except (TypeError, ValueError):
        pass
    return str(value).strip().lower() in _NA_TOKENS


def _min_maf(raw):
    """Min AF across a comma-joined multi-SNP haplotype (CRISPRme_plots.py:58-60)."""
    if _is_na(raw):
        return None
    vals = []
    for tok in str(raw).split(","):
        tok = tok.strip()
        if _is_na(tok):
            continue
        try:
            vals.append(float(tok))
        except ValueError:
            continue
    return min(vals) if vals else None


def _first_non_na(raw):
    """First non-NA token from a comma-joined field (e.g. rsID list)."""
    if _is_na(raw):
        return None
    for tok in str(raw).split(","):
        tok = tok.strip()
        if not _is_na(tok):
            return tok
    return None


def _count_samples(raw) -> int:
    """Count NAMED carrier samples in a comma-joined ``Variant_samples`` field.

    Each token is one individual (e.g. ``NA20853``, ``HGDP00779``); note real IDs
    like ``NA20853`` are NOT NA tokens (only the bare word ``na`` is). Returns 0
    for a blank / NA / placeholder field. On a genotyped index this list is
    populated in both analysis modes; under ``--per-sample`` it is pruned to the
    EXACT carriers of the (cis) haplotype, so a worst-possible reconstruction that
    no single individual actually carries comes back 0 -> not observed."""
    if _is_na(raw):
        return 0
    n = 0
    for tok in str(raw).split(","):
        if not _is_na(tok.strip()):
            n += 1
    return n


def _count_variants(raw) -> int:
    """Count the distinct variants contributing to an off-target, from a comma-joined
    variant field (e.g. ``Variant_info_genome``). Used to tell a SINGLE-variant
    off-target (guaranteed present in >=1 individual whenever its AF>0) from a
    MULTI-variant combination (whose cis co-occurrence cannot be asserted from a
    sites-only panel). Returns 0 for a blank/NA field."""
    if _is_na(raw):
        return 0
    n = 0
    for tok in str(raw).split(","):
        if not _is_na(tok.strip()):
            n += 1
    return n


def _has_indel(raw) -> bool:
    """True iff a comma-joined variant field holds a variant of the indel path (a REF or
    an ALT longer than one base: an indel, or a multi-base record of equal length, an
    MNV, which CRISPRitz also puts in a fake-indel window), in any of the forms
    _norm_one_variant reads or the ``chrom;pos;ref;alt`` form it returns."""
    if _is_na(raw):
        return False
    for tok in str(raw).split(","):
        tok = tok.strip()
        coord = tok if tok.count(";") >= 3 else _norm_one_variant(tok)[0]
        parts = coord.split(";") if coord else []
        if len(parts) >= 4 and (len(parts[2].split()[0]) > 1
                                or len(parts[3].split()[0]) > 1):
            return True
    return False


def _norm_one_variant(tok):
    """Normalize ONE variant token to (``chrom;pos;ref;alt``, rsID_or_None).

    Handles the three coexisting genomic-info forms seen in CRISPRme output:
      * colon, no chr-prefix, optional ';rs' suffix:  '7:66994210:A:G;rs113993993'
      * colon indel:                                  '16:60153651:CCTT:C'
      * underscore, chr-prefixed (indels):            'chr12_113513560_G_A'
      * bare rsID (no coordinate):                    'rs753117762'
    Returns (coord, rsid) where coord is ``chr<chrom>;<pos>;<ref>;<alt>`` (or None
    if the token carries no coordinate) and rsid is any rs-id found (or None)."""
    tok = (tok or "").strip()
    if not tok or _is_na(tok):
        return None, None
    rsid = None
    core = tok
    # split off an ';rs...' companion rsID if present (coord and rsid coexist)
    if ";" in tok:
        coord_parts, rs_parts = [], []
        for p in tok.split(";"):
            p = p.strip()
            if not p:
                continue
            (rs_parts if p.lower().startswith("rs") else coord_parts).append(p)
        rsid = rs_parts[0] if rs_parts else None
        core = coord_parts[0] if coord_parts else None
    if core is None:
        return None, rsid
    # a bare rsID with no coordinate
    if core.lower().startswith("rs") and ":" not in core and "_" not in core:
        return None, rsid or core
    fields = core.split(":") if ":" in core else (core.split("_") if "_" in core else None)
    if not fields or len(fields) < 4:
        return None, rsid
    chrom, pos, ref, alt = fields[0], fields[1], fields[2], fields[3]
    if not str(chrom).lower().startswith("chr"):
        chrom = "chr" + str(chrom)
    return f"{chrom};{pos};{ref};{alt}", rsid


def _format_variant_id(genome_raw, rsid_raw):
    """Render the Variant cell as ``chrom;pos;ref;alt`` (the coordinate form the
    user asked for), keeping the rsID as a companion in parentheses. Multi-SNP
    haplotypes (comma-joined) are normalized per token. Falls back to the rsID
    when no coordinate is available (e.g. an rsID-only row)."""
    coords, rsids = [], []
    if not _is_na(genome_raw):
        for tok in str(genome_raw).split(","):
            c, r = _norm_one_variant(tok)
            if c:
                coords.append(c)
            if r:
                rsids.append(r)
    if not _is_na(rsid_raw):
        for tok in str(rsid_raw).split(","):
            tok = tok.strip()
            if tok and tok.lower().startswith("rs"):
                rsids.append(tok)
    coords = list(dict.fromkeys(coords))   # dedup, preserve order
    rsids = list(dict.fromkeys(rsids))
    if coords:
        out = ",".join(coords)
        if rsids:
            out += " (" + ",".join(rsids) + ")"
        return out
    if rsids:
        return ",".join(rsids)
    # last resort: whatever non-NA token the genome field holds
    return _first_non_na(genome_raw)


def _to_int_series(series):
    return pd.to_numeric(series, errors="coerce").fillna(-1).astype(int)


def _canon_pos(v):
    """Canonical plain-integer-string form of a genomic position, so a
    float-typed value (e.g. `517957.0`, from a numeric column that
    upcasted to float64 because SOME row has NaN -- combined_hg38.tsv,
    loaded without dtype=str, does this on paternal_only/maternal_only
    rows) and a string-typed value (e.g. `"517957"`, from a `dtype=str`
    load of a haplotype's own integrated_results.tsv) compare equal.
    Real bug, caught 2026-09-10: comparing `str(517957.0)` == `"517957.0"`
    against `"517957"` never matches, so a naive (chrom, str(pos)) identity
    check silently treats every mappable site as unmatched."""
    try:
        return str(int(round(float(v))))
    except (TypeError, ValueError):
        return str(v)


def _known_native_keys(chrom_series, pos_series):
    """A (chrom, position) identity set for "is this raw-coordinate site
    actually mappable" lookups, tolerant of a small liftOver-boundary
    off-by-N (checked directly: off-by-1 and off-by-2 cases both occur).

    Real, separate bug, caught 2026-09-10 right after fixing `_canon_pos()`'s
    float-vs-string mismatch: even with positions canonicalized, roughly
    half the remaining "private" sites turned out to be genuinely mappable
    sites whose recorded native-side coordinate in `combined_hg38.tsv` is a
    couple bp off from the SAME site's own row in that haplotype's raw
    `integrated_results.tsv` (confirmed directly: e.g. chr1:231889077 in the
    raw file vs. chr1:231889076 reconciled -- off by 1; chr9:97985822 vs.
    chr9:97985820 -- off by 2) -- a liftOver-pipeline boundary-convention
    artifact, not a second independent bug in this code. A real,
    structurally non-mappable site (liftOver truly rejected it, e.g.
    chr9:67041469) has NO nearby combined-table entry at ANY distance
    (checked directly up to 10bp), confirming the window just needs to
    cover the boundary artifact, not grow indefinitely.
    Widening a known chrom+position to its 5bp neighborhood (pos-2..pos+2)
    has no real risk of merging two DISTINCT off-target sites for the same
    guide -- those are never within a few bp of each other in practice."""
    known = set()
    for chrom, raw_pos in zip(chrom_series.astype(str), pos_series):
        try:
            p = int(round(float(raw_pos)))
        except (TypeError, ValueError):
            known.add((chrom, str(raw_pos)))
            continue
        known.update((chrom, str(p + d)) for d in range(-2, 3))
    return known


def _to_float_series(series):
    return pd.to_numeric(series, errors="coerce")


def _scored(num):
    """CFD/CRISPR-Bulge are defined on [0,1]. Anything else -- the ``do_scores=False``
    sentinel ``-1.000`` that the pipeline writes for non-SpCas9 / non-3nt-PAM /
    5'-PAM nucleases (Cas12a etc.), plus NaN/None -- is 'not scored' -> None."""
    if num is None:
        return None
    try:
        if pd.isna(num):
            return None
        f = float(num)
    except (TypeError, ValueError):
        return None
    return f if 0.0 <= f <= 1.0 else None


def _in_range(series):
    """A float Series masked to [0,1]; out-of-range / unparseable -> NaN, so the
    -1.000 not-scored sentinel never counts, sorts, or thresholds as a real score."""
    s = _to_float_series(series)
    return s.where((s >= 0.0) & (s <= 1.0))


# What the risk card and the validation panel say, in place of their score tables, of a run
# that computed neither score (a Cas12a or other non-SpCas9 nuclease, a 5' PAM): its tables
# all read 0, as "no site at risk" (cli5 D6).
NO_SCORE_NOTE = (
    "CFD and CRISPR-Bulge are defined for a 20-nt spacer with a 3&prime; SpCas9-family "
    "PAM: neither is computed for this nuclease, so no site is scored, and the "
    "validation panel is chosen by mismatches and bulges alone."
)


def cfd_computed(df, cols):
    """True when the CFD column exists AND has >=1 in-range [0,1] value (i.e. real
    scores, not the all-(-1) sentinel emitted for out-of-CFD-regime nucleases)."""
    if "cfd" not in cols or cols["cfd"] not in df.columns:
        return False
    return bool(_in_range(df[cols["cfd"]]).notna().any())


def crispr_bulge_computed(df, cols):
    """True when the CRISPR_BULGE_score projection column exists AND has >=1 in-range
    [0,1] value. The stable schema always ships the CRISPR-Bulge columns; a dict-less /
    CRISPR-Bulge-off / non-SpCas9 run either omits them or fills them with the -1
    sentinel. We include the CRISPR-Bulge path only when a real score is present.
    """
    if "crispr_bulge" not in cols or cols["crispr_bulge"] not in df.columns:
        return False
    return bool(_in_range(df[cols["crispr_bulge"]]).notna().any())


# --------------------------------------------------------------------------- #
# Curated column projection (ONE set shared by the table + every download file)
# --------------------------------------------------------------------------- #
def _gene_region_class(gencode_value, gene_dist=None):
    """Collapse the site's gene context into ONE readable region class, so a
    reviewer can tell at a glance whether an off-target sits in a coding exon, a
    UTR, an intron, or intergenic space -- without parsing a set like
    ``"CDS,exon,gene,transcript(-)"``.

    Thin report-side wrapper over the shared ``utils.gene_region_class`` -- the SINGLE
    source of truth also used by ``resultIntegrator`` (the raw ``Annotation_gene_region``
    column) and the web, so every report surface reports the SAME class for a site. It
    stays coherent with the ``Gene`` / ``Gene_distance_kb`` columns: a non-zero
    ``gene_dist`` (outside every protein-coding gene body) -> ``intergenic``; when inside
    a gene the sub-region is read from the ``Annotation_GENCODE`` feature-set with
    precedence CDS > 5'UTR > 3'UTR > exon > intron. See ``utils.gene_region_class``.
    """
    return gene_region_class(gencode_value, gene_dist, missing=CURATED_MISSING)


def _curated_cell(kind, row, cols, gate_prefix="_gate_cfd"):
    """Compute the display value for one curated column of one row.

    Values are resolved BY NAME, via ``cols``, from WHICHEVER projection ``cols``
    points at: the highest_CFD one by default, and the highest_CRISPR_BULGE one on the
    CRISPR-Bulge table, whose caller passes ``cb_axis_cols(...)`` together with
    ``gate_prefix="_gate_cb"`` so the carrier-gate verdict comes from the same
    alignment block as the columns. ``cfd`` is NOT repointed by ``cb_axis_cols`` --
    the integrator writes no CFD on that projection -- so on that path the CFD cell is
    the site's CFD alignment's score beside this row's CRISPR-Bulge alignment.
    Anything missing / blank degrades to ``CURATED_MISSING`` ("-"). ``rank`` and
    ``crispr_bulge`` are handled by the caller (rank is positional; CRISPR-Bulge is dropped
    entirely when not computed). Returns a plain string, Excel-ready.
    """
    def _get(key):
        return row.get(cols[key]) if key in cols else None

    if kind == "chrom":
        v = _get("chrom")
    elif kind == "pos":
        v = _get("pos")
    elif kind == "strand":
        v = _get("strand")
    elif kind == "aligned_spacer":
        # the aligned guide/spacer (+PAM), bulge columns as '-'; shown above the two
        # aligned protospacers so the three read like a pairwise alignment
        v = _get("aln_spacer")
    elif kind == "aligned_ref":
        # the REFERENCE protospacer of this site, its own column beside the ALT one so a
        # reader can see WHICH base the variant changes (and order the flanking oligos
        # for a validation assay against the right allele). "-" when the site has no
        # reference alignment at all -- a variant-created site absent from the reference
        # (Not_found_in_REF): there is no reference protospacer to show, and the ALT
        # column below still carries the sequence that exists.
        v = _get("aln_ref")
    elif kind == "aligned":
        # ALT with REF fallback
        v = row.get(cols["aln_alt"]) if "aln_alt" in cols else None
        if _is_na(v):
            v = row.get(cols["aln_ref"]) if "aln_ref" in cols else None
    elif kind == "mm":
        v = _get("mm")
    elif kind == "bulges":
        v = _get("bulges")
    elif kind == "mmb":
        v = _get("mmb")
    elif kind == "cfd":
        # CFD is PRINTED to 4 decimals: it is a CALIBRATED score that uses the whole
        # 0-1 range (its own thresholds are 0.05 / 0.2 / 0.5), so the width separates
        # every value a reader acts on. The 4th place is PADDING, not precision -- the
        # search writes CFD at "{:.3f}" (new_simple_analysis.py), so it is always 0:
        # measured on a real run, 0 of 1000 top-1000 rows have a non-zero 4th decimal.
        # Kept at 4 for column alignment; a reader must not read the 4th place as
        # information, and METHODS section 8 says so too. CRISPR-Bulge, below, is a ranking number whose operating point
        # is 1.9e-4 -- hence the different format there, not an oversight here.
        num = _scored(pd.to_numeric(_get("cfd"), errors="coerce")) if "cfd" in cols else None
        return f"{num:.4f}" if num is not None else CURATED_MISSING
    elif kind == "cfd_ref":
        # as CFD above: calibrated, 0-1, 4 decimals
        num = _scored(pd.to_numeric(_get("cfd_ref"), errors="coerce")) if "cfd_ref" in cols else None
        return f"{num:.4f}" if num is not None else CURATED_MISSING
    elif kind == "crispr_bulge":
        # the post-analyses' own 6 significant digits (cb_operating_point.score_text), NOT
        # 4 decimals: those printed the same "0.0002" on both sides of the sensitive
        # operating point (1.9e-4) and "0.0000" for nearly every row of a top-1000 by
        # CRISPR-Bulge. An unscored row keeps CURATED_MISSING; a true 0 reads "0".
        num = _scored(pd.to_numeric(_get("crispr_bulge"), errors="coerce")) if "crispr_bulge" in cols else None
        return cbop.score_text(num) if num is not None else CURATED_MISSING
    elif kind == "crispr_bulge_ref":
        num = _scored(pd.to_numeric(_get("crispr_bulge_ref"), errors="coerce")) if "crispr_bulge_ref" in cols else None
        return cbop.score_text(num) if num is not None else CURATED_MISSING
    elif kind == "origin":
        v = _get("origin")
        if not _is_na(v):
            return str(v).upper()
        return CURATED_MISSING
    elif kind == "pam_creation":
        v = _get("pam_creation")
    elif kind == "variant":
        # chrom;pos;ref;alt (coordinate form) with the rsID kept as a companion;
        # falls back to rsID only when no coordinate is available.
        genome_raw = _get("var_genome") if "var_genome" in cols else None
        rsid_raw = _get("rsid") if "rsid" in cols else None
        v = _format_variant_id(genome_raw, rsid_raw)
    elif kind == "maf":
        maf = _min_maf(_get("maf")) if "maf" in cols else None
        # em-dash when blank (MAF footnote explains the blanks)
        return f"{maf:.2e}" if isinstance(maf, float) else CURATED_MISSING
    elif kind == "gene_name":
        v = _get("gene_name")
    elif kind == "gene_dist":
        v = _get("gene_dist")
    elif kind == "gene_region":
        # derived single-class region: intergenic pinned to the protein-coding
        # Gene_distance_kb (coherent with the Gene columns), sub-region from GENCODE
        return _gene_region_class(_get("gene_region"), _get("gene_dist"))
    elif kind == "gencode":
        v = _get("gencode")
    elif kind == "encode":
        v = _get("encode")
    elif kind == "dhs":
        v = _get("dhs")
    elif kind == "cosmic":
        v = _get("cosmic")
    elif kind == "intogen":
        v = _get("intogen")
    elif kind == "complex_region":
        # TOTAL variants in the surrounding protospacer window (NOT this row's
        # variant) -- rendered "N in window" so it can't be misread as the
        # per-target Variant count -- with the sequences the window spells when it is
        # hyperdense, and its four-allele positions. Full note + IUPAC live in
        # integrated_results.tsv and the bundled regions BED.
        v = _get("complex_region")
        if _is_na(v):
            return CURATED_MISSING
        return _density_cell(str(v))
    elif kind == "perfect_match":
        # "Yes" for a perfect genomic match (0 mismatches + 0 bulges): a candidate
        # cut site with no a-priori on/off-target distinction. Blank otherwise.
        raw = _get("mmb")
        num = pd.to_numeric(raw, errors="coerce") if raw is not None else None
        return "Yes" if (num is not None and pd.notna(num) and int(num) == 0) else CURATED_MISSING
    elif kind == "observed":
        # Is this off-target supported by >=1 REAL individual?
        #   reference site          -> "reference"  (present in essentially everyone)
        #   >=1 NAMED carrier       -> "N carrier(s)"  (genotyped index: exact carriers;
        #                              under --per-sample these are the EXACT cis carriers)
        #   single contributing variant, no roster (sites-only panel) -> "observed":
        #                              a lone variant with AF>0 is by definition carried
        #                              by >=1 individual, so the off-target is real even
        #                              though we cannot name the carrier.
        #   >=2 contributing variants, no roster -> "putative": the combination's cis
        #                              co-occurrence cannot be asserted without genotypes.
        origin = _get("origin")
        o = str(origin).strip().lower() if not _is_na(origin) else ""
        if o == "ref":
            return "reference"
        n = _count_samples(_get("samples"))
        nvar = _count_variants(_get("var_genome")) if "var_genome" in cols else 0
        # the carrier gate's label of a row it checked (tiers A, C1, C2: a row of two or
        # more variants, and a row of one every haplotype carrying which has an indel in
        # the target), but for a per-sample row, whose named carriers are its cis carriers
        # already
        # the gate has one verdict PER ALIGNMENT BLOCK (_GATE_BLOCKS). It must be read
        # from the block whose variants this row shows: in the CRISPR-Bulge table those
        # are the CB axis's, and on a real run the two axes name a DIFFERENT variant set
        # on 16% of CB-scored rows -- so the CFD verdict there would describe variants
        # the row does not show, and could read "no haplotype carries them together"
        # about a set that is not on screen.
        tier = row.get(f"{gate_prefix}_tier")
        if tier in ("A", "C1", "C2") and not (_PER_SAMPLE and n > 0):
            return str(row.get(f"{gate_prefix}_label"))
        if n > 0:
            if _PER_SAMPLE and not _greedy_union(row, cols):
                # --per-sample: the roster is the EXACT cis carriers (phased) -- but for
                # a dense window's greedy alignment on a dataset without the dict-less
                # tiers (_greedy_union), whose roster is the union below
                return f"{n} cis carrier{'' if n == 1 else 's'}"
            if nvar >= 2 and not _has_indel(_get("var_genome")):
                # population-level, multi-variant window: the roster is the worst-case
                # UNION of samples carrying >=1 of the combination's variants, NOT cis
                # carriers -- the stacked combination may exist on no one haplotype
                # (possible chimera). --per-sample resolves the true cis carriers.
                # An indel row's roster is resolved per carrier haplotype in both modes
                # (indel_snp_cis.resolve_target): the individuals that carry the indel
                # with the row's SNP alts, so it falls through to "N carriers".
                # Plain ASCII: this cell is shared by the HTML table AND the TSV downloads.
                return f"{n} carrier{'' if n == 1 else 's'} (>=1 of {nvar} vars, poss. chimera)"
            # population-level, single variant: carriers of that one variant
            return f"{n} carrier{'' if n == 1 else 's'}"
        if nvar <= 1:
            return "observed"  # single variant, AF>0 => carried by >=1 individual
        return "putative"      # multi-variant combination, cis co-occurrence unconfirmed
    else:
        v = None

    if _is_na(v):
        return CURATED_MISSING
    return str(v)


def _density_counts(df, cols):
    """The rows in a hyperdense window (2^HYPERDENSE_BITS sequences or more), and those in one
    holding a four-allele position (High_variant_density_region), for the inputs card."""
    n_hyperdense = n_four_allele = 0
    if "complex_region" in cols and cols["complex_region"] in df.columns:
        for v in df[cols["complex_region"]]:
            if _is_na(v):
                continue
            cell = _density_cell(str(v))
            if " sequences)" in cell:
                n_hyperdense += 1
            if "four-allele" in cell:
                n_four_allele += 1
    return n_hyperdense, n_four_allele


def _density_cell(note):
    """The High_complexity_region cell of a High_variant_density_region note: "N in window"
    for a dense window, with "(2^F sequences)" when it is hyperdense (2^HYPERDENSE_BITS
    sequences or more), and "K four-allele position(s)" when it holds any. Plain ASCII: the
    cell is shared by the HTML table AND the TSV downloads."""
    parts = []
    if _dense_note(note):
        head = note.split(")", 1)[0]
        n = re.search(r"\((\d+) variants", head)
        f = re.search(r"2\^([0-9.]+) sequences", head)
        if n:
            cell = f"{n.group(1)} in window"
            if f and float(f.group(1)) >= wdens.HYPERDENSE_BITS:
                cell += f" (2^{float(f.group(1)):.1f} sequences)"
            parts.append(cell)
        else:
            parts.append("dense window")
    q = re.search(r"four_allele_positions=([^;\s]+)", note)
    if q:
        k = len(q.group(1).split(","))
        parts.append(f"{k} four-allele position{'' if k == 1 else 's'}")
    return "; ".join(parts) if parts else "dense window"


def curated_headers(has_crispr_bulge):
    """The curated display headers, dropping the ML-score column when not computed
    (and MAF when ``_DROP_MAF`` is set). The ML-score header is "CRISPR-Bulge"; the
    internal kind stays "crispr_bulge"."""
    return [(scorer_label() if kind == "crispr_bulge"
             else (scorer_label() + "_ref" if kind == "crispr_bulge_ref" else h))
            for h, kind in _active_columns()
            if kind not in ("crispr_bulge", "crispr_bulge_ref") or has_crispr_bulge]


def build_curated_frame(sub_df, cols, has_crispr_bulge, start_rank=1,
                        gate_prefix="_gate_cfd"):
    """Project a sub-frame onto the ONE curated column set (rows in input order).

    The result is a plain string DataFrame with the curated display headers as
    columns (``rank`` first, CRISPR-Bulge only when computed), used BOTH to write the
    exported TSVs (top1000/panel/per-tier) and, via ``build_table_html``, the
    in-report table -- so the table and every download share exactly the same
    columns, in the same order, resolved by name (missing -> "-").
    """
    headers = curated_headers(has_crispr_bulge)
    kinds = [kind for _h, kind in _active_columns()
             if kind not in ("crispr_bulge", "crispr_bulge_ref") or has_crispr_bulge]
    data = {h: [] for h in headers}
    for offset, (_idx, row) in enumerate(sub_df.iterrows()):
        for h, kind in zip(headers, kinds):
            if kind == "rank":
                data[h].append(str(start_rank + offset))
            else:
                data[h].append(_curated_cell(kind, row, cols, gate_prefix))
    return pd.DataFrame(data, columns=headers)


def write_curated_tsv(sub_df, cols, has_crispr_bulge, path, start_rank=1,
                      gate_prefix="_gate_cfd"):
    """Write a sub-frame as a curated-column TSV (shared by every download)."""
    build_curated_frame(sub_df, cols, has_crispr_bulge, start_rank=start_rank,
                        gate_prefix=gate_prefix).to_csv(
        path, sep="\t", index=False
    )


# --------------------------------------------------------------------------- #
# Canonical partition (variant / reference / on-target) -- single source
# --------------------------------------------------------------------------- #
def partition_masks(df, cols):
    """Return (variant_mask, reference_mask, ontarget_mask) over df.

    variant-created := Not_found_in_REF == "y" (fallback: origin == alt)
    on-target       := mm+b == 0
    reference       := everything else

    By construction the three masks are disjoint and cover every row, so
    variant.sum() + reference.sum() + ontarget.sum() == len(df) EXACTLY.
    """
    n = len(df)
    if "mmb" in cols:
        ontarget = _to_int_series(df[cols["mmb"]]) == 0
    else:
        ontarget = pd.Series([False] * n, index=df.index)

    if "not_in_ref" in cols:
        variant_raw = (
            df[cols["not_in_ref"]].astype(str).str.strip().str.lower().eq("y")
        )
    elif "origin" in cols:
        variant_raw = df[cols["origin"]].astype(str).str.strip().str.lower().eq("alt")
    else:
        variant_raw = pd.Series([False] * n, index=df.index)

    # on-target takes precedence, so the three are mutually exclusive
    variant = variant_raw & (~ontarget)
    reference = (~variant) & (~ontarget)
    return variant, reference, ontarget


def dedupe_reference_rows(df, cols):
    """Drop duplicate REFERENCE rows, keeping one per (chrom,pos,strand,target).

    The locus-completeness rule (METHODS.md sec 4) emits the reference off-target
    for every candidate window, so the same reference site can appear more than
    once (once per co-located variant haplotype / per score projection). The
    reference off-target is variant-independent, so those repeats are the SAME
    site and would over-count it in the matrix / plots / table / panel.

    Only REFERENCE rows are de-duplicated, keyed on their site identity
    (chromosome + position + strand + aligned REF protospacer, using whichever of
    those columns are resolvable). VARIANT rows are left untouched -- distinct
    haplotypes at one locus are genuinely different variant off-targets -- and so
    are on-target rows. Distinct reference loci (different chrom/pos/strand/target)
    are preserved. The raw integrated_results dump bundled in the ZIP is a direct
    copy of the source file and is NOT affected. No-op when no identity column is
    resolvable or there are no duplicates. Returns a (possibly) shorter DataFrame.
    """
    _variant, reference, _ontarget = partition_masks(df, cols)
    if not bool(reference.any()):
        return df
    key_keys = [k for k in ("chrom", "pos", "strand", "aln_ref") if k in cols]
    if not key_keys:
        return df  # cannot form a site identity -> leave rows as-is
    key = pd.Series([""] * len(df), index=df.index)
    for k in key_keys:
        key = key.str.cat(df[cols[k]].astype(str), sep="\x1f")
    # duplicate reference rows: reference AND a repeated identity key, keeping first
    dup_ref = reference & key.duplicated(keep="first")
    if not bool(dup_ref.any()):
        return df
    return df[~dup_ref]


# --------------------------------------------------------------------------- #
# Aggregated Specificity Score (.<jobid>.acfd_CFD.txt)
# --------------------------------------------------------------------------- #
def read_specificity_score(result_dir, job_id, guides, criterion="CFD", safe_root=None):
    """Read an aggregated specificity score (0-100) from the acfd sidecar.

    ``criterion`` selects the scorer the aggregate is built from: "CFD" (the primary,
    default -> ``.<job>.acfd_CFD.txt``) or "CRISPR-Bulge" (the ML scorer ->
    ``.<job>.acfd_CRISPR-Bulge.txt``). Both sidecars are written by process_summaries
    with the SAME 100/(100+sum_scores) form; the CRISPR-Bulge sum excludes the -1.0
    out-of-domain sentinel (process_summaries.py).

    File format (process_summaries.py): ``<guide>\\t<score>\\tNA\\tNA`` where
    <score> = 100/(100+sum_scores) in [0,1). The report/web convert it to 0-100 via
    x*100 and show "score not available" when x>=1 (i.e. no scoreable off-targets).
    Returns a display string. ``safe_root``: the web results pages' data folder, the file
    then read as safe_files reaches it from there (``_open_text``).
    """
    _na = f"{criterion} score not available"  # back-compat: "CFD score not available"
    if not result_dir:
        return _na
    acfd_file = os.path.join(result_dir, f".{job_id}.acfd_{criterion}.txt")
    if not _is_file(acfd_file, safe_root):
        return _na
    try:  # (safe_root: the web pages' read, _open_text)
        with _open_text(acfd_file, safe_root) as handle:
            lines = [ln for ln in handle.read().strip().split("\n") if ln.strip()]
    except OSError:
        return _na
    # map guide -> score; if a single guide, take the only/first row
    by_guide = {}
    for ln in lines:
        parts = ln.split("\t")
        if len(parts) >= 2:
            try:
                by_guide[parts[0].strip()] = float(parts[1])
            except ValueError:
                continue
    if not by_guide:
        return _na

    def _fmt(x):
        if 0 <= x < 1:
            return f"{x * 100:.3f}"
        return _na

    if len(by_guide) == 1:
        return _fmt(next(iter(by_guide.values())))
    # multi-guide: label per guide (in the order they appear in the table)
    ordered = guides if guides else list(by_guide.keys())
    parts = []
    for g in ordered:
        if g in by_guide:
            parts.append(f"{g}: {_fmt(by_guide[g])}")
    return "; ".join(parts) if parts else "CFD score not available"


# --------------------------------------------------------------------------- #
# Assembly-search per-guide MM x bulge grid (shared by the live Dash results
# page AND this module's own combined-report builder -- moved here 2026-09-05
# so both callers use one real implementation instead of two copies that
# could drift apart).
# --------------------------------------------------------------------------- #
def load_general_target_count(hap_dir: str, hap_output_name: str, guide: str,
                              safe_root: Optional[str] = None):
    """Real per-haplotype MM x bulge count grid -- built the SAME way
    complete-search's own per-haplotype report.html builds its Section-1
    matrix (`build_mmb_matrix()` on that haplotype's `integrated_results.tsv`,
    binned on `Mismatches_(fewest_mm+b)`/`Bulges_(fewest_mm+b)`), not read
    from the legacy `.{job_id}.general_target_count.{guide}_CFD.txt` sidecar
    this function used before 2026-09-10.

    That sidecar is written by `process_summaries.py` from the
    HIGHEST-CFD-per-cluster pass (`retrieve_best_target()`'s `_(highest_CFD)`
    selection) -- a DIFFERENT representative alignment per cluster than the
    FEWEST-mm+b-per-cluster pass `build_mmb_matrix()` (and thus every real
    per-haplotype report.html, including the ones bundled into this same
    combined report under `paternal/`/`maternal/`) actually bins on. The two
    can disagree a lot: caught 2026-09-10 when a user compared the combined
    report's PATERNAL 0-bulge/4-mismatch cell (78, from the old `_CFD.txt`
    file) against that SAME haplotype's own bundled report.html (59, from
    `build_mmb_matrix()`) and asked why they differed -- real data, real
    guide, real haplotype, same run, genuinely different binning convention.
    Switching this function to `build_mmb_matrix()` makes the combined
    report's matrix agree with the per-haplotype reports bundled alongside
    it (both now read the fewest-mm+b columns), and also fixes the live
    results page's own analogous table (`results_page.py`'s
    `update_table_general_profile`, the only other caller of this function)
    to the same real complete-search convention.

    `hap_output_name` is no longer used (kept for caller-signature
    compatibility); `guide` narrows to that guide's own rows when the
    haplotype's `integrated_results.tsv` covers more than one guide -- real
    complete-search runs share one mm/bulge config across all guides in a
    run, so this is a safety filter, not a behavior change, for the (today
    always-true) single-guide case.

    Still returns only the REFERENCE half (assembly-search never runs with
    `--vcf`, so the VARIANT half `build_mmb_matrix()` always also returns is
    structurally all-zero here) -- same contract as before 2026-09-10.

    ``safe_root``: the web results pages' data folder, each file then read as safe_files
    reaches it from there (``_open_text``)."""
    integrated_tsv = resolve_integrated_tsv(hap_dir, safe_root)
    if integrated_tsv is None:
        return None
    try:
        compression = "gzip" if integrated_tsv.endswith(".gz") else None
        kwargs = dict(sep="\t", dtype=str, compression=compression, na_filter=False,
                      low_memory=False)
        if safe_root is not None:  # (the web pages' read, _open_text)
            df = safe_files.read_csv(integrated_tsv, safe_root, **kwargs)
        else:
            df = pd.read_csv(integrated_tsv, **kwargs)
    except (OSError, pd.errors.ParserError):
        return None
    cols = _resolve(df.columns, list(_COLS.keys()))
    if guide and "guide" in cols and cols["guide"] in df.columns:
        guide_mask = df[cols["guide"]].astype(str).str.strip() == str(guide).strip()
        if guide_mask.any():
            df = df[guide_mask]
    df = dedupe_reference_rows(df, cols)
    meta = build_summary_meta(hap_dir, integrated_tsv, df, cols, safe_root=safe_root)
    matrix = build_mmb_matrix(df, cols, meta)
    if not matrix or not matrix.get("groups"):
        return None
    reference_rows = matrix["groups"][0][1]  # [(bulge, total, [per_mm...]), ...]
    if not reference_rows:
        return None
    return pd.DataFrame([per_mm for _, _, per_mm in reference_rows])


def grid_totals(grid) -> List[str]:
    return [str(int(grid.iloc[j, :].astype(float).sum())) for j in range(len(grid))]


def build_grid_row_cells(
    pat_grid, mat_grid, n_mm_cols: int, max_total_edits: Optional[int] = None
) -> Dict[str, str]:
    """Mirrors complete-search's own "both" (REF/VAR) stacking exactly
    (results_page.py's update_table_general_profile: per-origin bulge
    labels, a REFERENCE/VARIANT tag on each block's middle row, a blank
    separator line between blocks) -- Paternal/Maternal stand in for
    Reference/Variant, sourced from two independent files instead of one
    shared file split in half. Returns multi-line ("\\n"-joined) cell
    strings; render with a monospace/whiteSpace:pre style (Dash's
    style_data, or an inline `style="white-space:pre"` in plain HTML).

    `max_total_edits`, when given, marks a cell "-" instead of showing its
    real (guaranteed-zero) value whenever that row's bulge count + that
    column's mismatch count exceeds the cap -- that combination was never
    searchable at all, so a bare "0" there reads as "searched, found none"
    when it should read as "not applicable" (2026-09-06, requested after a
    real run showed a plain 0 in an unreachable cell)."""
    pat_n = len(pat_grid) if pat_grid is not None else 0
    mat_n = len(mat_grid) if mat_grid is not None else 0
    bulge_lines = [str(j) for j in range(pat_n)] + [""] + [str(j) for j in range(mat_n)]
    pat_totals = grid_totals(pat_grid) if pat_grid is not None else []
    mat_totals = grid_totals(mat_grid) if mat_grid is not None else []
    pat_mid, mat_mid = pat_n // 2, mat_n // 2
    # Fixed-width space padding, not tabs: a tab's rendered width depends on
    # the preceding text's length, so "PATERNAL\t"/"MATERNAL\t" don't land at
    # the same column as a bare "\t" on the unlabeled lines (verified
    # directly -- this is what produced misaligned numbers on the live page
    # before this fix). ljust() to a fixed character width is deterministic
    # in a monospace, whiteSpace:pre cell regardless of label length.
    _LABEL_WIDTH = 10
    total_lines = [
        f"{'PATERNAL' if j == pat_mid else '':<{_LABEL_WIDTH}}{t}"
        for j, t in enumerate(pat_totals)
    ]
    total_lines.append("")
    total_lines += [
        f"{'MATERNAL' if j == mat_mid else '':<{_LABEL_WIDTH}}{t}"
        for j, t in enumerate(mat_totals)
    ]
    def _col_values(grid, mm_i: int) -> List[str]:
        if grid is None or mm_i >= grid.shape[1]:
            return []
        out = []
        for bulge_i in range(len(grid)):
            # bulge count (row) + mismatch count (this column) exceeding the
            # run's own --max-total-edits cap was never a searchable
            # combination -- its real value is guaranteed 0, but showing a
            # bare "0" there reads as "searched, found none" rather than
            # "not applicable". "-" instead, only when the cap is known.
            if max_total_edits is not None and (bulge_i + mm_i) > max_total_edits:
                out.append("-")
            else:
                out.append(str(grid.iloc[bulge_i, mm_i]))
        return out

    cells = {"# Bulges": "\n".join(bulge_lines), "Total": "\n".join(total_lines)}
    for mm_i in range(n_mm_cols):
        pat_col = _col_values(pat_grid, mm_i)
        mat_col = _col_values(mat_grid, mm_i)
        cells[f"{mm_i}MM"] = "\n".join(pat_col + [""] + mat_col)
    return cells


# --------------------------------------------------------------------------- #
# Summary metadata: .Params.txt / .version.txt / filename fallback
# --------------------------------------------------------------------------- #
def _open_text(path, safe_root=None):
    """``path`` opened as text; with ``safe_root``, the web results pages' data folder, as
    safe_files reaches it from there: each folder below it opened in turn with no link
    followed, no ``..``, and the file a regular one. A link another user put in a search's
    folder, or in Results/ under the name of the folder a job's file gives (the assembly
    page's haplotype folders), was read, and shown, by the web app."""
    return safe_files.open_read(path, safe_root) if safe_root is not None else open(path)


def _is_file(path, safe_root=None):
    """``os.path.isfile(path)``; with ``safe_root``, safe_files' (``_open_text``)."""
    return safe_files.is_file(path, safe_root) if safe_root is not None else \
        os.path.isfile(path)


def _read_kv_sidecar(path, safe_root=None):
    """Read a tab-separated ``key\\tvalue`` sidecar (Params.txt/.version.txt)."""
    out = {}
    if not path or not _is_file(path, safe_root):
        return out
    try:
        with _open_text(path, safe_root) as handle:
            for line in handle:
                line = line.rstrip("\n")
                if "\t" not in line:
                    continue
                key, _, val = line.partition("\t")
                out[key.strip()] = val.strip()
    except OSError:
        pass
    return out


def _normalize_genome(genome):
    """Display form of a genome token: strip a trailing ``_ref``/``_reference``
    marker some web/CLI configs append to the reference-genome directory name
    (e.g. ``hg38_ref`` -> ``hg38``), so the report header shows the assembly, not
    an internal folder suffix. Genome-agnostic (works for mm10, custom, ...)."""
    g = str(genome or "").strip()
    for suf in ("_reference", "_ref"):
        if g.lower().endswith(suf) and len(g) > len(suf):
            return g[: -len(suf)]
    return g


# What a multi-guide search writes in place of <guide> in its results file names
# (submit_job_automated_new_multiple_vcfs.sh). It is not a guide, and its own '_' is not
# the separator between <guide>+<pam> and <ref>.
MULTI_GUIDE_TOKEN = "Multiple_spacers"


def _dataset_label(vcf, genome):
    """The label of the VCF folder ``vcf`` of a search of ``genome``: its name after the
    genome's ("hg38_1000G_HGDP" -> "1000G+HGDP"), or "" for none (a reference-only search
    names it "_", or "<genome>_ref", whose bare "ref"/"reference" is no dataset)."""
    vcf_tokens = vcf.split("_")
    if vcf_tokens and vcf_tokens[0] == genome:
        vcf_tokens = vcf_tokens[1:]
    return "+".join(t for t in vcf_tokens if t and t.lower() not in ("ref", "reference"))


def _parse_results_filename(tsv_path):
    """Fallback summary from ``<guide>+<pam>_<ref>+<vcf>_<mm>+<bmax>_integrated_results.tsv``.

    e.g. CTCTCAGCTGGTACACGGCANNN+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv
      -> guide=CTCTCAGCTGGTACACGGCANNN, pam=NRG, genome=hg38,
         datasets=1000G+HGDP, vcf=hg38_1000G_HGDP, mm=6, bMax=3

    A multi-guide search names <guide> ``Multiple_spacers`` (no guide is decoded;
    the guides are read from the table). ``vcf`` is the VCF folder name as the
    pipeline wrote it, which also names the run's ``Dictionaries/registry_<vcf>``.
    """
    info = {}
    base = os.path.basename(tsv_path)
    for suffix in (
        "_integrated_results.tsv.gz",
        "_integrated_results.tsv",
        ".bestMerge.txt.integrated_results.tsv",
    ):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
            break
    multi_guide = base.startswith(MULTI_GUIDE_TOKEN + "+")
    if multi_guide:
        base = base[len(MULTI_GUIDE_TOKEN) + 1:]  # <pam>_<ref>+<vcf>_<mm>+<bmax>
    # <guide>+<pam>_<ref>+<vcf>_<mm>+<bmax>
    try:
        guide_pam, rest = base.split("_", 1)
        if multi_guide:
            info["pam"] = guide_pam
        elif "+" in guide_pam:
            info["guide"], info["pam"] = guide_pam.split("+", 1)
        else:
            info["guide"] = guide_pam
        # rest = <ref>+<vcf>_<mm>+<bmax>  (vcf may itself contain '_')
        if "_" in rest:
            genome_vcf, mm_b = rest.rsplit("_", 1)
        else:
            genome_vcf, mm_b = rest, ""
        if "+" in genome_vcf:
            info["genome"], vcf = genome_vcf.split("+", 1)
            info["genome"] = _normalize_genome(info["genome"])
            label = _dataset_label(vcf, info["genome"])
            if label:
                info["datasets"] = label
                info["vcf"] = vcf
            # else: leave datasets unset (a reference-only search names the vcf "_")
        else:
            info["genome"] = _normalize_genome(genome_vcf)
        if "+" in mm_b:
            info["mm"], info["bmax"] = mm_b.split("+", 1)
    except ValueError:
        pass
    return info


# The "Variant dataset(s)" label of a reference-only search, which searched no variant
# dataset (build_summary_meta then also sets meta["reference_only"]). It said "none
# (reference genome only)", of a haplotype of assembly-search too, whose search is one of
# a personal genome with no variant dataset (RV1-F2).
REFERENCE_ONLY_DATASETS = "none (no variant dataset searched)"

# The record of the indexes a search took, which the search script writes into its result
# folder (since 2.10.0), bundled as indexes_searched.txt beside Params.txt.
INDEXES_SEARCHED_FILE = ".indexes_searched.txt"


def _without_index_dir(value):
    """Drop the ``(in /abs/path)`` the search records beside an index name.

    The record is written with the library's absolute path, which is the author's
    machine in a shipped report ("/srv/local/lp698/..."): a reader learns nothing from
    it, and a report meant to travel should not carry one. The index NAME, which is
    what identifies the build, is kept. Only a parenthetical that opens with "in " and
    holds a path separator is removed, so a parenthetical that says something else
    survives untouched.
    """
    return re.sub(r"\s*\(in [^)]*[/\\][^)]*\)", "", str(value))


def build_summary_meta(result_dir, tsv_path, df, cols, params_override=None,
                       safe_root=None):
    """Collect summary metadata used by the header card and matrix.

    Returns a dict with resolved guide list, nuclease, pam, genome, datasets, mm,
    bdna, brna, bmax, max_edits, date, version, and the canonical partition
    counts (n_total, n_variant, n_reference, n_ontarget, n_offtarget), and
    reference_only (True when the search used no variant dataset).

    ``safe_root``: the web results pages' data folder, each file then read as safe_files
    reaches it from there (``_open_text``).
    """
    params = {}
    version = None
    date = None
    if result_dir:
        params = _read_kv_sidecar(os.path.join(result_dir, ".Params.txt"), safe_root)
        if not params:
            params = _read_kv_sidecar(os.path.join(result_dir, "Params.txt"), safe_root)
        ver = _read_kv_sidecar(os.path.join(result_dir, ".version.txt"), safe_root)
        version = ver.get("crisprme_version")
        for probe in (".Params.txt", "Params.txt", os.path.basename(tsv_path)):
            candidate = os.path.join(result_dir, probe)
            try:
                mtime = (safe_files.stat_file(candidate, safe_root).st_mtime
                         if safe_root is not None else os.path.getmtime(candidate)
                         if os.path.isfile(candidate) else None)
            except OSError:
                mtime = None
            if mtime is not None:
                date = datetime.fromtimestamp(mtime).strftime("%Y-%m-%d")
                break
    if params_override:
        params = {**params, **params_override}

    # which ML scorer produced the second score column (.Params.txt "Scorer"); sets the
    # module-level active scorer that drives the column's display label + tier thresholds.
    _set_active_scorer(params.get("Scorer"))

    # search mode marker written by complete-search and by the web form
    # (.search_mode = "population-level" | "per-sample"): the mode that ran. Which mode is
    # the default depends on the index (since 2.8.0 per-sample on a genotyped + phased one,
    # population-level otherwise), and the marker does not say whether the mode was the
    # default or asked for, so the report names the mode, not how it was chosen. A missing
    # marker reads as population-level, so older result dirs still surface its caveat.
    # Legacy 2.5.3 markers ("fast"/"full") are mapped for back-compat when rendering old
    # result dirs.
    search_mode = "population-level"
    if result_dir:
        try:
            with _open_text(os.path.join(result_dir, ".search_mode"), safe_root) as _smf:
                _sm = _smf.read().strip().lower()
                if _sm in ("per-sample", "full"):  # "full" = legacy 2.5.3 alias
                    search_mode = "per-sample"
                elif _sm in ("population-level", "fast"):  # "fast" = legacy 2.5.3 alias
                    search_mode = "population-level"
        except OSError:
            pass
    # the datasets a complete-search (or a web search job) resolved without the dict-less
    # tiers, in either mode (.untiered_datasets, one per line; absent when every dataset has
    # them, and for a run of an earlier release): its banner says what their results lack,
    # and so does the Search mode row. Beside them, every dataset it searched
    # (.variant_datasets): no column says which dataset a row comes from, so what holds of
    # their rows alone is said of a row only when they are all of them (untiered_all,
    # _greedy_union). (Neither names a sites-only dataset without the tiers, which gives
    # no row.)
    untiered, searched = [], []
    if result_dir:
        for _name, _into in ((".untiered_datasets", untiered),
                             (".variant_datasets", searched)):
            try:
                with _open_text(os.path.join(result_dir, _name), safe_root) as _udf:
                    _into.extend(_l.strip() for _l in _udf if _l.strip())
            except OSError:
                pass

    fn = _parse_results_filename(tsv_path)

    guides = []
    if "guide" in cols and cols["guide"] in df.columns:
        guides = [g for g in df[cols["guide"]].dropna().unique().tolist()]
    if not guides and fn.get("guide"):
        guides = [fn["guide"]]

    pam = params.get("Pam") or fn.get("pam") or "n/a"
    nuclease = params.get("Nuclease") or "n/a"
    genome = _normalize_genome(
        params.get("Genome_selected")
        or params.get("Genome_ref")
        or fn.get("genome")
        or ""
    ) or "n/a"

    variant, reference, ontarget = partition_masks(df, cols)
    n_total = len(df)
    n_variant = int(variant.sum())
    n_reference = int(reference.sum())
    n_ontarget = int(ontarget.sum())
    n_offtarget = n_total - n_ontarget

    datasets = fn.get("datasets")
    vcf_name = fn.get("vcf")
    # Every variant dataset the search searched, from the copy of the --vcf list the search
    # script reads in its result folder (.vcf_list_searched.txt, since 2.10.0; none for a
    # reference-only search): the results file is named after the last one alone, so a
    # search of two or more was reported as one of the last, with its registry's panel
    # and counts (RV1-F1). Each was searched with its own panel and registry, so none is
    # the run's: the counts of no registry are credited to it (_registry_variant_count).
    vcf_names = []
    if result_dir:
        try:
            with _open_text(os.path.join(result_dir, ".vcf_list_searched.txt"),
                            safe_root) as _vl:
                vcf_names = list(dict.fromkeys(
                    os.path.basename(os.path.normpath(_l.strip())) for _l in _vl
                    if _l.strip() and _l.strip() != "_"))
        except OSError:
            pass
    if len(vcf_names) > 1:
        datasets = ", ".join(_dataset_label(_v, genome) or _v for _v in vcf_names)
        vcf_name = None
    # A reference-only search (no --vcf; "reference only" on the web form) searched no
    # variant dataset. Both .Params.txt writers (crisprme.py and the web) record
    # Ref_comp False exactly then. A folder without that key falls back to the names:
    # no dataset in the results file name and no "+<dataset>" in Genome_idx, whose
    # reference index name (e.g. NGG_2_hg38) must not be read as a dataset. A run with
    # a variant-created off-target is never reference-only.
    ref_comp = str(params.get("Ref_comp", "")).strip()
    if ref_comp:
        reference_only = "False" in ref_comp
    else:
        reference_only = not datasets and "+" not in str(params.get("Genome_idx", ""))
    reference_only = reference_only and n_variant == 0
    if reference_only:
        datasets = REFERENCE_ONLY_DATASETS
    elif not datasets:
        idx = params.get("Genome_idx", "")
        if "True" in ref_comp:
            datasets = "reference + variants"
        elif idx and idx != "None":
            datasets = idx
        else:
            datasets = "reference only"

    def _int_or_none(x):
        try:
            return int(str(x).strip())
        except (TypeError, ValueError):
            return None

    mm = params.get("Mismatches") or fn.get("mm") or "n/a"
    mm_int = _int_or_none(mm)
    bdna = params.get("DNA")
    brna = params.get("RNA")
    bmax = params.get("Max_bulges") or fn.get("bmax") or "n/a"
    bmax_int = _int_or_none(bmax)
    max_edits = params.get("Max_total_edits") or "n/a"

    # observed max mismatches+bulges on the FEWEST-mm+b (score-neutral) alignment --
    # the basis the off-target matrix uses. A site can still exceed the search cap
    # here only when its minimal alignment against the shown allele does (it is then
    # within budget against the OTHER allele). Falls back to the default mmb column.
    obs_max_mmb = None
    _obs_col = "Mismatches+bulges_(fewest_mm+b)"
    if _obs_col not in df.columns:
        _obs_col = cols["mmb"] if ("mmb" in cols and cols["mmb"] in df.columns) else None
    if _obs_col is not None:
        _mm = _to_int_series(df[_obs_col])
        _mm = _mm[_mm >= 0]
        if len(_mm):
            obs_max_mmb = int(_mm.max())

    n_hyperdense_rows, n_four_allele_rows = _density_counts(df, cols)

    # The indexes the search took (the search script records them since 2.10.0, in
    # .indexes_searched.txt beside the parameters, which the web compares byte for byte to
    # reuse a job): which answered it, and how, where Genome_idx says what was asked for,
    # which another index may have served, or none. A run of an earlier release has none.
    # Prune_pam: complete-search records the flag in the parameters, given or taken by
    # itself; the search script records it in the record where the search took it by itself:
    # one the web launched, or one complete-search took it for ("auto").
    taken = _read_kv_sidecar(os.path.join(result_dir, INDEXES_SEARCHED_FILE), safe_root) \
        if result_dir else {}
    indexes = []
    if taken.get("Reference_index"):
        indexes.append(("Reference index searched",
                        _without_index_dir(taken["Reference_index"])))
    for key in sorted(k for k in taken if k.startswith("Variant_index:")):
        indexes.append((f"Variant index searched ({key.split(':', 1)[1]})",
                        _without_index_dir(taken[key])))
    if "auto" in (params.get("Prune_pam"), taken.get("Prune_pam")):
        indexes.append(("PAM pruning", "--prune-pam, which the search took by itself: an "
                                       "index it searched serves this PAM only pruned to it"))

    return {
        "guides": guides,
        "guide_display": ", ".join(guides) if guides else "n/a",
        "nuclease": nuclease,
        "pam": pam,
        "genome": genome,
        "datasets": datasets,
        "indexes": indexes,
        # the VCF folder name the results file carries (None when it names no dataset, or
        # the search searched more than one)
        "vcf_name": vcf_name,
        # every VCF folder the search searched, when its result folder says (2.10.0 on)
        "vcf_names": vcf_names,
        "mm": str(mm),
        "mm_int": mm_int,
        "bdna": bdna,
        "brna": brna,
        "bmax": str(bmax),
        "bmax_int": bmax_int,
        "max_edits": str(max_edits),
        "date": date or "n/a",
        "version": version,
        "n_total": n_total,
        "n_variant": n_variant,
        "n_reference": n_reference,
        "n_ontarget": n_ontarget,
        "n_offtarget": n_offtarget,
        "obs_max_mmb": obs_max_mmb,
        "search_mode": search_mode,
        "untiered": untiered,
        # True when every dataset the search names is one of them
        "untiered_all": bool(untiered) and bool(searched) and set(searched) <= set(untiered),
        "reference_only": reference_only,
        # complete-search's --max-degeneracy (.Params.txt "Max_degeneracy"; absent when off)
        "max_degeneracy": params.get("Max_degeneracy"),
        # the sites-only density guard's bits (.Params.txt "Sites_only_density_guard"; -1:
        # turned off; absent before CRISPRme 2.10.0's guard, or in a web search)
        "sites_only_guard": params.get("Sites_only_density_guard"),
        "n_hyperdense_rows": n_hyperdense_rows,
        "n_four_allele_rows": n_four_allele_rows,
    }


# --------------------------------------------------------------------------- #
# SECTION 1: global off-target-by-MM-and-B matrix (REFERENCE vs VARIANT)
# --------------------------------------------------------------------------- #
def build_mmb_matrix(df, cols, meta):
    """Off-targets binned by origin(REFERENCE/VARIANT) x bulge x mismatch.

    Laid out as the web result-page top matrix: columns Total, 0MM..<mm>MM; rows
    grouped REFERENCE then VARIANT, within each a row per bulge count 0..maxbulges.
    Split by origin only (variant := Not_found_in_REF=="y", a site that exists only
    because of a variant; the web page's VARIANT is every site whose reported alignment
    is a variant one, so its VARIANT total can be larger); PERFECT matches
    (mm+b==0) are INCLUDED as putative off-targets in the 0MM/0B cell, because a
    guide's intended on-target cannot be told from a perfect-match off-target a
    priori. So REFERENCE + VARIANT matrix totals == the grand total of all sites.

    Extent is chosen so EVERY off-target lands in a cell:
      * bulge rows span 0..(bDNA + bRNA)  -- NOT Max_bulges, which under-counts
        when both a DNA and an RNA bulge co-occur (bDNA=2, bRNA=2 -> rows 0..4);
      * mm columns span 0..Mismatches (0..6).
    If the OBSERVED max ever exceeds the configured span (defensive), the extent
    grows to cover it so no off-target is silently dropped -- guaranteeing the
    matrix REFERENCE + VARIANT totals equal the canonical partition off-target
    totals (REFERENCE + VARIANT + on-target == grand total). Returns a dict with
    ``mm_cols`` (0..mm) and ``groups`` = list of (label, [ (bulge, total, [per-mm
    counts]) ... ]).
    """
    # Origin split ONLY (perfect matches mm+b==0 are kept, not excluded), so the
    # 0MM/0B cell reports the guide's perfect genomic match(es) as putative
    # off-targets alongside everything else.
    if "not_in_ref" in cols:
        variant = df[cols["not_in_ref"]].astype(str).str.strip().str.lower().eq("y")
    elif "origin" in cols:
        variant = df[cols["origin"]].astype(str).str.strip().str.lower().eq("alt")
    else:
        variant = pd.Series([False] * len(df), index=df.index)
    reference = ~variant

    # Place each site by its FEWEST-mismatch+bulge alignment -- the score-NEUTRAL
    # view (it minimizes edits regardless of CFD vs CRISPR-Bulge), so the matrix does not
    # privilege the higher-edit highest-CFD alignment. Every off-target was found
    # because its minimal alignment is within budget, so almost all sites land in
    # budget here; the few remaining beyond-budget cells are sites within budget
    # against their OTHER allele. Falls back to the default columns if absent.
    _mm_col = "Mismatches_(fewest_mm+b)"
    _b_col = "Bulges_(fewest_mm+b)"
    if _mm_col not in df.columns:
        _mm_col = cols["mm"] if "mm" in cols else None
    if _b_col not in df.columns:
        _b_col = cols["bulges"] if "bulges" in cols else None
    mm_series = _to_int_series(df[_mm_col]) if _mm_col is not None else None
    b_series = _to_int_series(df[_b_col]) if _b_col is not None else None
    if mm_series is None or b_series is None:
        return None

    obs_max_mm = int(mm_series[mm_series >= 0].max()) if (mm_series >= 0).any() else 0
    obs_max_b = int(b_series[b_series >= 0].max()) if (b_series >= 0).any() else 0

    # column extent: run's configured Mismatches, grown to cover observed
    max_mm = meta.get("mm_int")
    max_mm = obs_max_mm if max_mm is None else max(max_mm, obs_max_mm)

    # row extent: bDNA + bRNA (total simultaneous bulges), grown to cover observed.
    # Fall back to Max_bulges, then observed, when DNA/RNA counts are unavailable.
    def _int_or_none(x):
        try:
            return int(str(x).strip())
        except (TypeError, ValueError):
            return None

    bdna = _int_or_none(meta.get("bdna"))
    brna = _int_or_none(meta.get("brna"))
    if bdna is not None and brna is not None:
        max_b = bdna + brna
    elif meta.get("bmax_int") is not None:
        max_b = meta["bmax_int"]
    else:
        max_b = obs_max_b
    max_b = max(max_b, obs_max_b)

    mm_cols = list(range(0, max_mm + 1))

    def _rows_for(mask):
        rows = []
        for b in range(0, max_b + 1):
            b_mask = mask & (b_series == b)
            per_mm = [int((b_mask & (mm_series == m)).sum()) for m in mm_cols]
            total = int(b_mask.sum())
            rows.append((b, total, per_mm))
        return rows

    groups = [
        ("REFERENCE", _rows_for(reference)),
        ("VARIANT", _rows_for(variant)),
    ]

    # --- Per-(DNA,RNA)-bulge breakdown (report comment 1: count off-targets by
    # bulge TYPE, not just total). A DNA bulge is an extra base in the DNA, shown
    # as a gap '-' in the GUIDE-aligned string (always populated); RNA bulges are
    # then total - DNA (the protospacer-aligned string is often NA for
    # reference-origin rows, so we DERIVE RNA rather than count its gaps). The
    # Bulge_type column only lists the distinct types present, so it can't split
    # a mixed count -- the guide-gap method can. Validated on 4.24M real mega rows:
    # dna<=total and rna>=0 for every row. Feature-detected: omitted (None) when
    # the guide-aligned column is absent, so nothing breaks on older inputs.
    guide_aln_col = next(
        (c for c in ("Aligned_spacer+PAM_(fewest_mm+b)", "Aligned_spacer+PAM")
         if c in df.columns),
        None,
    )
    bulge_type_groups = None
    if guide_aln_col is not None:
        b_pos = b_series.clip(lower=0)
        dna_series = (
            df[guide_aln_col].astype(str).str.count("-").fillna(0).astype(int)
            .clip(lower=0)
        )
        dna_series = pd.Series(
            np.minimum(dna_series.to_numpy(), b_pos.to_numpy()), index=df.index
        )
        # only meaningful where a bulge count is known (b>=0); elsewhere dna=0
        dna_series = dna_series.where(b_series >= 0, 0)

        def _bulge_rows_for(mask):
            rows = []
            for tot in range(0, max_b + 1):  # include tot==0 (0D/0R) so this table
                for d in range(0, tot + 1):  # is a strict superset of the MM/B matrix
                    r = tot - d
                    pair = mask & (b_series == tot) & (dna_series == d)
                    total = int(pair.sum())
                    if total == 0:
                        continue
                    per_mm = [int((pair & (mm_series == m)).sum()) for m in mm_cols]
                    rows.append(((d, r), total, per_mm))
            return rows

        bulge_type_groups = [
            ("REFERENCE", _bulge_rows_for(reference)),
            ("VARIANT", _bulge_rows_for(variant)),
        ]

    return {
        "mm_cols": mm_cols,
        "groups": groups,
        "bulge_type_groups": bulge_type_groups,
    }


def _limits_block(mm, bulges, max_edits, reference_only=False):
    """What this analysis did NOT look for -- stated on the report, not only in METHODS.

    The FDA guidance asks what was searched; a reader also has to be able to see the
    edge of it. Every bound is taken from THIS run's own parameters, never hardcoded:
    a block that named another run's budget would be worse than none.
    """
    return (
        '<div style="margin-top:12px;padding-top:10px;border-top:1px solid #cbd5e0;'
        'font-size:0.9em;color:#475569">'
        '<div style="font-weight:600;color:#334155;margin-bottom:4px">'
        'Limitations of this analysis</div>'
        '<ul style="margin:0 0 0 1.1em;padding:0">'
        f'<li>The enumeration is <b>bounded by the search criteria above</b> '
        f'({_esc(mm)} mismatches, bulges {_esc(bulges)}, at most {_esc(max_edits)} total '
        'edits). Sites needing more were not enumerated; their absence here is not '
        'evidence of absence.</li>'
        + ('' if reference_only else
           '<li>Only the variant classes the dataset carries are considered: SNVs and '
           'indels. <b>Structural variants, copy-number variants, large rearrangements '
           'and somatic variation are out of scope.</b></li>'
           '<li>Variant evidence comes from the panel named above. A variant absent from '
           'that panel is invisible here, and <b>its allele frequencies are not the '
           'intended patient population&rsquo;s</b> unless that population is represented '
           'in it.</li>')
        # a reference-only run searched NO variant data: saying a panel's frequencies
        # are not the patient's would describe a panel it never had, which is the kind
        # of unsupported claim this block exists to remove
        + ('<li>This search read <b>no variant data at all</b>: it is the reference '
           'sequence alone, so an off-target that exists only on a variant haplotype '
           'is not represented here.</li>' if reference_only else '')
        + '<li>This is a computational nomination over a reference assembly'
        + ('' if reference_only else ' and a population panel')
        + ' &mdash; <b>not a patient-specific analysis</b> of any individual to be '
          'dosed.</li>'
        '</ul></div>'
    )


def render_inputs_criteria(meta, variant_created_name=None, dataset_counts=None,
                           variant_count=None, no_registry=False, n_variant=None,
                           gate_row=None, guard_row=None):
    """'Analysis inputs & criteria' box (FDA off-target guidance VII.F.i / F.ii).

    States, in one place, the variant database(s), the variant inclusion policy
    (all common + rare, genic + intergenic, no CRISPRme-applied AF threshold), the
    allele-frequency basis, and the off-target search criteria (variant homology
    gain via fewer mismatches / lowered gaps + variant-created PAM detection).
    Everything is read from the run's meta (no hardcoded database names).
    ``variant_created_name`` is the ACTUAL bundled filename (``.tsv`` or ``.tsv.gz``)
    so the link never breaks; when absent the name is shown as plain text.
    ``n_variant`` (build_validation_panel's) is the number of variant-created off-targets,
    0 when the search has none.
    ``dataset_counts`` (``{dataset: n_individuals}`` from the samplesID files) and
    ``variant_count`` (``{'n_records', 'databases'}`` from the Tier-0 registry) add
    the panel size + database SNP-variant count to the inclusion row when known
    (registry sample counts preferred -- they match the AC/AN denominator).
    ``gate_row`` (render_gate_row): the carrier gate's row, after the Search mode one;
    ``guard_row`` (render_guard_row): the sites-only density guard's, after it.
    ``no_registry`` (_run_lacks_registry) says the run's index has no Tier-0 registry,
    so that no SNP+indel co-occurrence table was written; a registry this report does
    not find (results read away from their install) is not that.
    A reference-only search (``meta["reference_only"]``) gets only the database row
    ("none") and its search criteria against the genome it searched.
    """
    def _card(rows, caption=""):
        body = "".join(f'<tr><td class="k">{k}</td><td>{v}</td></tr>' for k, v in rows)
        return (
            '<div class="inputs-card" style="margin-top:1em;padding:14px 18px;'
            'background:#f7fafc;border:1px solid #cbd5e0;border-radius:10px">'
            '<div class="matrix-title">Analysis inputs &amp; criteria</div>'
            f'<table class="summary-table"><tbody>{body}</tbody></table>{caption}'
            f'{_limits_block(mm, bulges, max_edits, bool(meta.get("reference_only")))}</div>'
        )

    # bare <code>name</code>; _linkify_bundled_filenames makes every inline mention
    # of a bundled file (this one included) clickable in one uniform pass.
    vc_html = (
        f"<code>{_esc(variant_created_name)}</code>"
        if variant_created_name else "<code>variant_created.tsv</code>"
    )
    # variant_created_name is set only when the file is actually bundled (the slim
    # default report skips the variant_created tier, and writes no such file anywhere,
    # the result folder included), so key the prose off it: don't claim the archive or
    # the result folder holds a file it does not. The sites are the integrated results'
    # rows that only a variant makes (Not_found_in_REF), which the result folder holds.
    if variant_created_name:
        vc_note = f"the full list is bundled as {vc_html}."
    elif n_variant == 0:
        vc_note = "this search has none."
    else:
        vc_note = (
            "the full list is in the integrated results in the result folder (its rows "
            "whose <code>Not_found_in_REF</code> is <code>y</code>; <code>--report-full</code>, "
            "or Include the full report on the web form, bundles them as "
            "<code>variant_created.tsv</code>, gzipped when large)."
        )
    ds = meta.get("datasets", "n/a")
    mm = meta.get("mm", "n/a")
    bdna, brna = meta.get("bdna"), meta.get("brna")
    bulges = f"{bdna if bdna is not None else 'n/a'} / {brna if brna is not None else 'n/a'}"
    max_edits = meta.get("max_edits", "n/a")
    if meta.get("reference_only"):
        # no variant database, analysis mode, panel or allele frequency to state, and
        # no variant-contributed site: the criteria are the genome's alone, the one the
        # search named (a personal haplotype of assembly-search too)
        return _card([
            ("Variant database(s)", _esc(REFERENCE_ONLY_DATASETS)),
            ("Off-target search criteria",
             f"Sites in the genome searched ({_esc(meta.get('genome', 'n/a'))}) that differ "
             f"from the guide by up to {_esc(mm)} mismatches and DNA/RNA bulges up to "
             f"{_esc(bulges)} (max total edits {_esc(max_edits)})."),
        ])
    # The mode that ran, not how it was chosen: .search_mode does not record whether it was
    # the index's default (per-sample on a genotyped + phased index) or asked for
    # (--per-sample / --population-level, or the web form's choice).
    # The datasets a search resolved without the dict-less tiers (.untiered_datasets): the
    # Search mode and Allele-frequency basis rows say what complete-search's banner says of
    # them, in either mode.
    _ut = meta.get("untiered") or None
    _one = bool(_ut) and len(_ut) == 1
    if _ut and meta.get("search_mode") == "per-sample":
        # their classic per-sample dictionaries name the carriers, each SNP with the AF that
        # CRISPRitz add-variants copied into them from the VCF (an indel has the AF it copied
        # into the indel log, as on any index), none for a record whose INFO has AF at
        # another place than the VCF's first record on an index CRISPRitz 2.9.1 or earlier
        # built (METHODS section 8; maf_footnote), and, in a search before 2.10.0
        # (_GREEDY_DENSE), their post-analysis reported a window denser than
        # CRISPRME_IUPAC_CAP by its greedy worst-case alignment, listing the carriers of any
        # of the variants it takes
        sm_note = (
            "<strong>Per-sample</strong> &mdash; per-sample genotypes resolved into named "
            "carrier samples only for " + _untiered_named(_ut) + " "
            "(<code>Dictionaries/registry_&lt;vcf&gt;/</code> and "
            "<code>genotypes_&lt;vcf&gt;/</code>), only the classic per-sample dictionaries: the "
            "CONFIRMED/PUTATIVE cis phasing, the SNP+SNP co-occurrence and the exact joint "
            "allele frequency come from those tiers, and none of them is reported for "
            f"{'its' if _one else 'their'} variants, whose allele frequencies are the "
            "<code>AF</code> of those dictionaries (an indel's, of the index's indel log), "
            "which CRISPRitz <code>add-variants</code> copied from "
            f"{'its VCF' if _one else 'their VCFs'}: a variant whose <code>AF</code> they give "
            "as 0, or not at all, has no frequency. "
            + (f"Where {'its' if _one else 'their'} variants are dense, a window can "
               "still be reported by its greedy worst-case alignment, flagged in "
               "<code>High_complexity_region</code> (<code>High_variant_density_region</code> "
               "in the integrated results), whose listed carriers need not carry every variant "
               "in it. " if _GREEDY_DENSE else "")
            + "To get the tiers, " + _GET_THE_TIERS + "."
        )
    elif meta.get("search_mode") == "per-sample":
        sm_note = (
            "<strong>Per-sample</strong> &mdash; per-sample genotypes "
            "resolved into observed haplotypes, with named carrier samples and exact joint "
            "allele frequency (the per-sample resolution genotyped panels are built for). "
            "Each haplotype carries its own cis phase in the <code>Phase</code> column of "
            "<code>observed_haplotypes.tsv</code>: <code>CONFIRMED</code> (seen in cis on one "
            "real phased haplotype), <code>PUTATIVE</code> (not resolvable), "
            "<code>not-recorded</code>, or <code>not-computed-on-this-path</code> &mdash; the "
            "last two being facts about the RUN, not about the haplotype."
        )
    else:
        sm_note = (
            "<strong>Population-level</strong> &mdash; the SNP off-target analysis "
            "reports one <em>worst-possible</em> representative per variant window instead of "
            "enumerating every per-sample haplotype. CFD is the <strong>exact worst case</strong>; "
            f"{scorer_label()} is a best-effort screen. <strong>Per-sample carriers, CONFIRMED cis phasing "
            "and exact joint allele frequency are NOT computed</strong> &mdash; re-run the search "
            "per-sample (<code>--per-sample</code>, or Per-sample as the analysis on the web "
            "form) for that per-sample resolution on a genotyped panel (recommended for "
            "clinical validation). " + (
                # which --per-sample cannot give on a dataset without the tiers
                "On " + _untiered_named(_ut) + " (<code>Dictionaries/registry_&lt;vcf&gt;/</code> "
                "and <code>genotypes_&lt;vcf&gt;/</code>), only the classic per-sample "
                "dictionaries, <code>--per-sample</code> names the carrier samples only: the "
                "CONFIRMED/PUTATIVE cis phasing and the exact joint allele frequency come from "
                f"those tiers, and in either mode {'its' if _one else 'their'} variants' allele "
                "frequencies are the <code>AF</code> of those dictionaries (an indel's, of the "
                "index's indel log), which CRISPRitz <code>add-variants</code> copied from "
                f"{'its VCF' if _one else 'their VCFs'} (a variant whose <code>AF</code> they "
                "give as 0, or not at all, has no frequency)"
                + (f"; where {'its' if _one else 'their'} "
                   "variants are dense, it can still report a window by its greedy worst-case "
                   "alignment, whose listed carriers need not carry every variant in it"
                   if _GREEDY_DENSE else "")
                + ". To get the tiers, " + _GET_THE_TIERS + ". " if _ut else ""
            ) + "For sites-only (aggregate) panels there are no "
            "per-sample genotypes, so this loses nothing (<code>--per-sample</code> is a no-op "
            "there). " + (
                "An off-target that needs an indel and a SNP beside it is reported in either mode, "
                "but this index has no Tier-0 registry, so no SNP+indel co-occurrence table is "
                "written." if no_registry else
                "SNP+indel co-occurrence is unaffected by the analysis mode.")
        )
    rows = [
        ("Variant database(s)", _esc(ds)),
        ("Search mode", sm_note),
    ] + ([gate_row] if gate_row else []) + ([guard_row] if guard_row else []) + [
        ("Variants included",
         "All variants present in the database(s) &mdash; common and rare, genic "
         "and intergenic, SNPs and insertions/deletions (indels)."
         + panel_and_variants_note(dataset_counts, variant_count)),
        ("Allele-frequency basis",
         (f"Minor/alternate allele frequency over the panel of the dataset each variant "
          f"comes from, each of {_esc(ds)} searched with its own: for genotyped databases "
          f"this is AC/AN across that panel; a frequency-only database contributes its "
          f"reported population allele frequency directly. "
          if len(meta.get("vcf_names") or []) > 1 else
          f"Combined-panel minor/alternate allele frequency over the merged "
          f"{_esc(ds)} panel: for genotyped databases this is AC/AN across the "
          f"panel; a frequency-only database contributes its reported population "
          f"allele frequency directly. ")
         + (f"For {_untiered_named(_ut)}, it is instead the <code>AF</code> of "
            f"{'its' if _one else 'their'} classic per-sample dictionaries (an indel's, of the "
            "index's indel log), which <code>add-variants</code> copied from "
            f"{'its VCF' if _one else 'their VCFs'}, as rounded there (a rare variant can read "
            "0). A variant whose <code>AF</code> they give as 0, or not at all, has no "
            "frequency, and its AF is then blank. " if _ut else "")
         + "Per-dataset and per-superpopulation frequencies are available in the "
         "interactive website."),
        ("Off-target search criteria",
         f"Sites where a variant increases homology to the guide by reducing "
         f"mismatches (up to {_esc(mm)}) and/or lowering gaps (DNA/RNA bulges up to "
         f"{_esc(bulges)}; max total edits {_esc(max_edits)}). Variant-created PAM "
         f"sequences are detected and flagged (<code>PAM_creation</code>). The "
         f"edit cap bounds the search against the variant-enriched (IUPAC-expanded) "
         f"genome; individual reported alignments &mdash; especially "
         f"variant-expanded ones &mdash; may show more total edits."
         + _degeneracy_note(meta.get("max_degeneracy"))),
        ("Variant-contributed sites",
         "Flagged by REF/ALT origin and <code>PAM_creation</code>; " + vc_note),
    ]
    if meta.get("n_hyperdense_rows") or meta.get("n_four_allele_rows"):
        rows.append(("Hyperdense and four-allele windows",
                     _hyperdense_windows_note(meta.get("n_hyperdense_rows") or 0,
                                              meta.get("n_four_allele_rows") or 0,
                                              meta.get("search_mode") == "per-sample")))
    return _card(
        rows,
        '<p class="caption">Provided to support an off-target analysis accounting '
        "for human genetic variation. The scientific justification for the database "
        "choice, any allele-frequency threshold, and any population stratification "
        "is the sponsor&rsquo;s to provide.</p>",
    )


def _degeneracy_note(max_degeneracy):
    """What complete-search's --max-degeneracy (.Params.txt "Max_degeneracy") did, for the
    search-criteria row: "" when it was not given. A row whose carriers hold its variants
    together on one phased haplotype (a per-sample report's CONFIRMED row) is kept whatever
    the columns it rests on, so the cap is stated with that exception."""
    try:
        k = int(str(max_degeneracy).strip())
    except (TypeError, ValueError):
        return ""
    return (
        f" A SNP variant row rests on at most {k} ambiguous column{'' if k == 1 else 's'} "
        f"(<code>--max-degeneracy {k}</code>) unless its carriers hold its variants together "
        "on one phased haplotype. An ambiguous column is one of the variant genome where the "
        "reference base would be a mismatch, or break the PAM, and the row&rsquo;s allele "
        "fits. A worst-case alignment was cut back to the strongest within that, and any other "
        "row resting on more without such carriers was left out."
    )


def _hyperdense_windows_note(n_hyperdense, n_four_allele, per_sample=False):
    """The inputs card's note on the rows in a hyperdense window (2^HYPERDENSE_BITS sequences
    or more) and in one holding a four-allele position. A population-level row there is a
    worst-case alignment, which such a window makes of alleles that seldom go together; a
    per-sample row names the individuals who carry it (``per_sample``)."""
    said = []
    if n_hyperdense:
        said.append(
            f"{n_hyperdense:,} reported off-target{'' if n_hyperdense == 1 else 's'} "
            f"lie{'s' if n_hyperdense == 1 else ''} in a hyperdense window, one spelling "
            f"2<sup>{wdens.HYPERDENSE_BITS}</sup> sequences or more (each two-allele column "
            "doubles the count, a three-allele one triples it, a four-allele one quadruples "
            "it): such a window matches nearly any guide somewhere"
            + ("." if per_sample else
               ", so a worst-case alignment there seldom exists in any one genome."))
    if n_four_allele:
        said.append(
            f"{n_four_allele:,} reported off-target{'' if n_four_allele == 1 else 's'} "
            f"lie{'s' if n_four_allele == 1 else ''} in a window holding a four-allele "
            "position, where all four bases are observed alleles: the variant genome writes it "
            "<code>Q</code>, which matches any base (an <code>N</code> is an assembly gap and "
            "matches nothing).")
    return " ".join(said) + (" Each is flagged in the <code>High_complexity_region</code> "
                             "column, which every curated table and TSV carries; most "
                             "such rows score too low to reach the top-1000 tables, where "
                             "the column is then blank.")


def render_summary_and_matrix(meta, spec_score, matrix, spec_score_cb=None):
    """Section 1 HTML: header card (left) + MM/B matrix (right)."""
    bdna = meta["bdna"]
    brna = meta["brna"]

    def _int_or_none(x):
        try:
            return int(str(x).strip())
        except (TypeError, ValueError):
            return None

    _bd, _br = _int_or_none(bdna), _int_or_none(brna)
    if _bd is not None and _br is not None:
        # bDNA / bRNA are PER-TYPE caps; a single alignment may carry both, so the
        # total bulge count reaches bDNA+bRNA (the matrix spans 0..bDNA+bRNA). The
        # old "(max {Max_bulges})" = max(bDNA,bRNA) read as a total cap and
        # contradicted the populated 3B/4B rows.
        bulge_disp = (
            f"{_bd} / {_br} (up to {_bd + _br} total; a DNA and an RNA bulge "
            "may co-occur in one alignment)"
        )
    else:
        bulge_disp = (
            f"{bdna if bdna is not None else 'n/a'} / "
            f"{brna if brna is not None else 'n/a'}"
        )

    # Each SITE is one row carrying both its reference and variant-carrier alignments
    # as columns; the matrix places it ONCE, by its FEWEST-mismatch+bulge alignment
    # (score-neutral). A few land beyond the max-total-edits budget: the reported
    # carrier allele exceeds it while the same row's reference allele stays in scope
    # (the raw search caps mismatches and bulges independently, so an alignment's total
    # can exceed the budget) -- distinct sites, not duplicates, not extra risk; greyed.
    # The full explanation is rendered as a caption BELOW the matrix (_greyed_note).
    _me = meta["max_edits"]
    _obs = meta.get("obs_max_mmb")
    _me_display, _greyed_note = _me, ""
    try:
        if _obs is not None and int(_obs) > int(_me):
            _me_display = f"{_me} (search cap)"
            _cap_bits = []
            if _bd is not None and _br is not None:
                _cap_bits.append(
                    f"up to {meta['mm']} mismatches and {_bd + _br} bulges "
                    f"({_bd} DNA + {_br} RNA)"
                )
            _cap_phrase = (
                f" The raw search caps mismatches and bulges independently &mdash; "
                f"{_cap_bits[0]} &mdash; so an alignment&rsquo;s total can exceed the budget."
                if _cap_bits else ""
            )
            _greyed_note = (
                f" A few sites reach up to {int(_obs)} total edits &mdash; the "
                f"<strong>greyed</strong> cells beyond the max-total-edits budget of "
                f"{_me}. There the reported (variant-carrier) allele exceeds the budget "
                f"while the <em>same row&rsquo;s</em> reference allele stays within scope."
                f"{_cap_phrase} These are the same distinct sites, kept for full locus "
                "coverage &mdash; not duplicates and not additional off-target risk."
            )
    except (TypeError, ValueError):
        pass

    left_rows = [
        ("gRNA (spacer+PAM)", meta["guide_display"]),
        ("Nuclease", meta["nuclease"]),
        ("PAM", meta["pam"]),
        ("Genome", meta["genome"]),
        ("Variant dataset(s)", meta["datasets"]),
        ("Mismatches", meta["mm"]),
        ("Bulges (DNA / RNA)", bulge_disp),
        ("Max total edits", _me_display),
    ] + list(meta.get("indexes") or [])
    # The legacy aggregated specificity score (100/(100+Σ)) is replaced by the
    # top-of-report OFF-TARGET RISK card (risk_card.py, calibrated per-scorer expected
    # counts). spec_score / spec_score_cb remain in the signature for compatibility but
    # are no longer rendered in this inputs card.
    left_html = "".join(
        f'<tr><td class="k">{_esc(k)}</td><td>{_esc(v)}</td></tr>'
        for k, v in left_rows
    )

    # right: the MM/B matrix, resolved by bulge TYPE (DNA vs RNA) when available.
    if matrix is None:
        matrix_html = "<p>Off-target matrix unavailable (missing MM/bulge columns).</p>"
    else:
        mm_cols = matrix["mm_cols"]
        # beyond-budget boundary: cells whose MM+B exceeds the search budget hold
        # reference/variant-reconstructed alignments of within-budget sites (kept for
        # coverage, not extra risk) -- gray them so the in-budget region reads clearly.
        try:
            _budget = int(_me)
        except (TypeError, ValueError):
            _budget = None

        def _mm_cell(count, b, mm):
            # highlight the 0 MM / 0 B cell (the perfect match(es)); gray beyond-budget
            if b == 0 and mm == 0 and count > 0:
                return f"<td style='font-weight:700;background:#fef2f2'>{count:,}</td>"
            if _budget is not None and (b + mm) > _budget:
                return (
                    f"<td style='background:#f1f5f9;color:#94a3b8' "
                    f"title='{b + mm} edits &gt; search budget {_budget}: "
                    f"reference/variant reconstruction, not extra off-target risk'>{count:,}</td>"
                )
            return f"<td>{count:,}</td>"

        btg = matrix.get("bulge_type_groups")
        body = []
        if btg and any(rows for _, rows in btg):
            # DNA/RNA-resolved table (report comment 1) -- a strict superset of the
            # coarse MM/B matrix (it includes the 0D/0R row), so it is the ONLY table.
            head_html = "".join(
                ['<th class="grp">Origin</th>', "<th>DNA bulges</th>",
                 "<th>RNA bulges</th>", "<th>Total</th>"]
                + [f"<th>{m}MM</th>" for m in mm_cols]
            )
            for label, rows in btg:
                if not rows:
                    continue
                grp_total = sum(r[1] for r in rows)
                first = True
                for (d, r), total, per_mm in rows:
                    cells = []
                    if first:
                        cells.append(
                            f'<td class="grp" rowspan="{len(rows)}">{_esc(label)}'
                            f'<br><span class="grp-total">({grp_total:,})</span></td>'
                        )
                        first = False
                    cells.append(f"<td>{d}</td><td>{r}</td>")
                    cells.append(f"<td class='tot'>{total:,}</td>")
                    cells += [_mm_cell(c, d + r, mm_cols[mi]) for mi, c in enumerate(per_mm)]
                    body.append("<tr>" + "".join(cells) + "</tr>")
        else:
            # fallback: total-bulge only (guide-aligned column unavailable to split)
            head_html = "".join(
                ['<th class="grp">Origin</th>', "<th>Bulges (B)</th>", "<th>Total</th>"]
                + [f"<th>{m}MM</th>" for m in mm_cols]
            )
            for label, rows in matrix["groups"]:
                grp_total = sum(r[1] for r in rows)
                first = True
                for b, total, per_mm in rows:
                    cells = []
                    if first:
                        cells.append(
                            f'<td class="grp" rowspan="{len(rows)}">{_esc(label)}'
                            f'<br><span class="grp-total">({grp_total:,})</span></td>'
                        )
                        first = False
                    cells.append(f"<td>{b}B</td>")
                    cells.append(f"<td class='tot'>{total:,}</td>")
                    cells += [_mm_cell(c, b, mm_cols[mi]) for mi, c in enumerate(per_mm)]
                    body.append("<tr>" + "".join(cells) + "</tr>")
        matrix_html = (
            '<div class="matrix-wrap"><table class="matrix">'
            f"<thead><tr>{head_html}</tr></thead>"
            f"<tbody>{''.join(body)}</tbody></table></div>"
        )

    # Matrix legend -> a FULL-WIDTH band BELOW the summary grid, so it uses the empty
    # bottom space (under the matrix) and the items flow across the page in columns
    # instead of stacking in the narrow left column. The run-specific greyed note (if any)
    # spans the full width below the columns.
    _grey_note_html = (
        f'<div class="ml-grey-note">{_greyed_note.strip()}</div>'
        if _greyed_note else ""
    )
    legend_html = (
        '<div class="matrix-legend">'
        '<div class="ml-title">Reading the matrix</div>'
        '<div class="ml-items">'
        '<div class="ml-item">'
        'The highlighted <strong>0&nbsp;MM / 0&nbsp;B</strong> cell holds the guide&rsquo;s '
        '<strong>perfect genomic match(es)</strong> &mdash; the candidate on-target(s), '
        'forced to the top of the validation panel below (sequence alone cannot tell the '
        'intended on-target from a perfect-match off-target).</div>'
        '<div class="ml-item"><strong>REFERENCE</strong> = target present in the reference '
        'genome (even if a variant also alters it); <strong>VARIANT</strong> = it exists '
        'only because a variant creates it (<code>Not_found_in_REF</code>).</div>'
        '<div class="ml-item"><strong>DNA bulge</strong> = an extra base in the genomic DNA '
        '(a gap in the guide); <strong>RNA bulge</strong> = an extra base in the spacer (a '
        'gap in the DNA).</div>'
        '<div class="ml-item">Each cell counts <strong>distinct</strong> putative off-target '
        'sites; every site is placed <strong>once</strong>, by its fewest-mismatch+bulge '
        'alignment (score-neutral), and never double-counted. Total = row sum across '
        'mismatches.</div>'
        '</div>'
        f'{_grey_note_html}'
        '</div>'
    )
    return f"""
<div class="summary-grid">
  <div class="summary-card">
    <table class="summary-table"><tbody>{left_html}</tbody></table>
  </div>
  <div class="matrix-card">
    <div class="matrix-title">On-target(s) and Putative Off-targets by Mismatch (MM) and Bulge (B)</div>
    {matrix_html}
  </div>
</div>
{legend_html}
"""


# --------------------------------------------------------------------------- #
# samplesID -> superpopulation mapping (for the simplified population plot)
# --------------------------------------------------------------------------- #
def _iter_samplesid_files(samplesid_dir):
    """All samplesID files under EITHER naming convention, deduped and sorted:

      * the finalized install layout ``<genome>_<db...>.samplesID.txt`` (e.g.
        ``hg38_1000G.samplesID.txt``, ``hg38_1000G_HGDP.samplesID.txt``) -- this
        is what a real install actually carries (setup_legacy_database.py renames
        the download to this form); AND
      * the classic/download name ``samplesID*.txt`` (e.g. ``samplesIDs.1000G.txt``).

    Config sidecars (``*.config.*``) are skipped. The old superpop loader only
    matched the second form, so on a real ``hg38_*.samplesID.txt`` install the
    superpopulation plot silently went blank -- this locator fixes that.
    """
    if not samplesid_dir or not os.path.isdir(samplesid_dir):
        return []
    seen, out = set(), []
    for pat in ("*.samplesID.txt", "samplesID*.txt"):
        for path in glob.glob(os.path.join(samplesid_dir, pat)):
            if ".config." in os.path.basename(path):
                continue
            if path not in seen:
                seen.add(path)
                out.append(path)
    return sorted(out)


def _samplesid_dataset_label(basename):
    """``(label, n_tokens)`` for a samplesID filename, or ``None`` if not a per-db
    sample list. ``n_tokens`` is the dataset-token count -- LOWER = more specific
    (a native per-db file), so the caller keeps the most-specific label per sample.
    Handles both ``<genome>_<db...>.samplesID.txt`` and classic ``samplesIDs.<db>.txt``.
    """
    if basename.endswith(".samplesID.txt"):
        base = basename[: -len(".samplesID.txt")]
        parts = base.split("_")
        if len(parts) < 2:
            return None  # need <genome>_<db...>
        return "_".join(parts[1:]), len(parts) - 1  # drop the genome token
    if basename.startswith("samplesID") and basename.endswith(".txt"):
        # classic samplesIDs.<db>.txt -> a single native db
        segs = basename[: -len(".txt")].split(".")
        if len(segs) < 2 or not segs[1]:
            return None
        return ".".join(segs[1:]), 1
    return None


def _unknown_superpop(value):
    """True for a SUPERPOPULATION_ID that names none (``unknown``, ``NA``, empty)."""
    return _is_na(value) or str(value).strip().lower() in ("unknown", "n/a", "-")


def load_sample_superpop(samplesid_dir, datasets_hint=""):
    """sample_id -> SUPERPOPULATION_ID, loaded from any samplesID files present.

    Mirrors process_summaries.py:38-63 (header
    ``#SAMPLE_ID\\tPOPULATION_ID\\tSUPERPOPULATION_ID\\tSEX``). Returns an empty
    dict when no samplesID files are resolvable; the caller then falls back to
    per-dataset (1000G vs HGDP) provenance.

    A sample several files name takes the superpopulation of the last one (by file
    name), except that one which gives none (``unknown``, ``NA``) never replaces one
    that does: the list the web Settings page writes for a VCF dataset added there
    gives ``unknown`` to a sample no other list names, and a list read later that
    shared samples with an installed panel turned them unknown in the report of
    every search of that panel.
    """
    mapping = {}
    for path in _iter_samplesid_files(samplesid_dir):
        try:
            with open(path) as handle:
                for line in handle:
                    if line.startswith("#"):
                        continue  # header (either #-prefixed or a blank first line)
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 3 and parts[0] and parts[0].upper() != "SAMPLE_ID":
                        known = mapping.get(parts[0])
                        if (known is not None and not _unknown_superpop(known)
                                and _unknown_superpop(parts[2])):
                            continue
                        mapping[parts[0]] = parts[2]
        except OSError:
            continue
    return mapping


def load_sample_dataset(samplesid_dir):
    """sample_id -> native dataset label, READ FROM the per-db samplesID files.

    A merged panel ships a combined ``<genome>_<db1>_<db2>...samplesID.txt`` plus
    per-db ``<genome>_<db>.samplesID.txt`` files. Each sample is assigned the label
    from the MOST SPECIFIC file it appears in (fewest dataset tokens) -- i.e. its
    native per-db provenance. Fully dynamic for ANY database(s); nothing hardcoded.
    The genome token (first ``_`` segment) is stripped to form the label. Returns
    ``{}`` when no samplesID files are resolvable (caller falls back to a heuristic).
    """
    best = {}  # sample_id -> (n_tokens, label)
    for path in _iter_samplesid_files(samplesid_dir):
        parsed = _samplesid_dataset_label(os.path.basename(path))
        if parsed is None:
            continue
        label, n_tokens = parsed
        try:
            with open(path) as handle:
                for line in handle:
                    line = line.rstrip("\n")
                    if not line or line.startswith("#"):
                        continue
                    sid = line.split("\t", 1)[0].strip()
                    if not sid or sid.upper() == "SAMPLE_ID":
                        continue
                    prev = best.get(sid)
                    if prev is None or n_tokens < prev[0]:
                        best[sid] = (n_tokens, label)
        except OSError:
            continue
    return {sid: lbl for sid, (_n, lbl) in best.items()}


def run_sample_ids(result_dir):
    """The samples a search ran with, as its script gathered them from its samplesID lists:
    ``.sampleID.txt`` in its result folder, one a row after a header, none for a search
    with no list. None where the folder has no such file (a report of a table alone)."""
    path = os.path.join(result_dir, ".sampleID.txt") if result_dir else None
    if not path or not os.path.isfile(path):
        return None
    ids = set()
    try:
        with open(path) as handle:
            for line in handle:
                sid = line.split("\t", 1)[0].strip()
                if sid and not sid.startswith("#"):
                    ids.add(sid)
    except OSError:
        return None
    return ids


def _dataset_of(sample_id):
    """Last-resort dataset-provenance heuristic when the per-db samplesID files are
    unavailable (see :func:`load_sample_dataset`, which is preferred)."""
    sid = sample_id.strip()
    if sid.startswith("HGDP"):
        return "HGDP"
    if sid.startswith("HG") or sid.startswith("NA"):
        return "1000G"
    return "other"


def dataset_individual_counts(samplesid_dir):
    """``{dataset_label: n_individuals}`` from the samplesID files -- CHEAP (just
    counts sample IDs; no VCF/genotype parsing). Each sample is counted under its
    MOST-SPECIFIC native dataset (see :func:`load_sample_dataset`), so 1000G and
    HGDP individuals are separated and the combined-panel superset does not double
    count. Returns ``{}`` when no samplesID files are resolvable."""
    ds = load_sample_dataset(samplesid_dir)  # sid -> native dataset label
    counts = {}
    for label in ds.values():
        counts[label] = counts.get(label, 0) + 1
    return counts


def _registry_variant_count(result_dir, meta):
    """Cheap database variant-count + CORRECTED genotyped panel sizes from the
    Tier-0 registry manifests -- index-only (no VCF access, no bcftools, no full
    scan). Returns ``{'n_records': int, 'databases': {label: sample_count}}`` or
    ``None``. Prefers a build-time ``variant_count.json`` sidecar; else sums the
    ``n_records`` key across the per-chrom ``reg_*.idx`` JSON headers (each a small
    manifest). Never raises, never scans VCFs.

    The registry ``sample_count`` is the GENOTYPED panel behind AC/AN (e.g. 3,477
    for 1000G+HGDP), which is authoritative over the samplesID-derived count (that
    can over-list individuals relative to the AC/AN denominator). ``n_records`` is
    the search-usable SNP-variant count (indels / no-carrier records excluded).
    ``None`` for a reference-only search, which searched no registry: the single
    installed one picked below must not be credited to it."""
    try:
        # (nor for a search of two or more datasets, each with a registry of its own)
        if not result_dir or meta.get("reference_only") or len(meta.get("vcf_names") or []) > 1:
            return None
        dict_dir = None
        for cand in (
            os.path.join(result_dir, "..", "..", "Dictionaries"),
            os.path.join(result_dir, "..", "Dictionaries"),
            os.path.join(os.getcwd(), "Dictionaries"),
        ):
            if os.path.isdir(cand):
                dict_dir = cand
                break
        if dict_dir is None:
            return None
        reg_dirs = [d for d in sorted(glob.glob(os.path.join(dict_dir, "registry_*")))
                    if os.path.isdir(d)]
        if not reg_dirs:
            return None
        # the run's own registry first: the pipeline names it after the VCF folder the
        # results file name carries (Dictionaries/registry_<vcf>). The token match below
        # takes the first registry whose name holds every token, which with more than one
        # installed can be another dataset's (registry_hg38_1000G_HGDP for hg38_HGDP).
        chosen = None
        vcf = meta.get("vcf_name")
        if vcf and os.path.isdir(os.path.join(dict_dir, f"registry_{vcf}")):
            chosen = os.path.join(dict_dir, f"registry_{vcf}")
        else:
            # pick the registry whose name carries the run's dataset tokens
            tokens = [t for t in str(meta.get("datasets", "")).replace("+", "_").split("_")
                      if t]
            for d in reg_dirs:
                name = os.path.basename(d).lower()
                if tokens and all(t.lower() in name for t in tokens):
                    chosen = d
                    break
        if chosen is None:
            chosen = reg_dirs[0] if len(reg_dirs) == 1 else None
        if chosen is None:
            return None

        def _dbs(manifest):
            return {
                k: v.get("sample_count")
                for k, v in (manifest.get("databases") or {}).items()
                if isinstance(v, dict) and v.get("sample_count")
            }

        sidecar = os.path.join(chosen, "variant_count.json")
        if os.path.isfile(sidecar):
            with open(sidecar) as fh:
                m = json.load(fh)
            n = int(m.get("n_records", 0) or 0)
            if n > 0:
                _ni = m.get("n_indels")
                return {
                    "n_records": n,
                    "n_indels": int(_ni) if _ni else None,
                    "databases": _dbs(m),
                }
        # fallback: sum n_records across the per-chrom reg_*.idx headers. The idx
        # files carry no indel count, so n_indels is only available from the
        # build-time sidecar above.
        total, dbs = 0, {}
        for p in sorted(glob.glob(os.path.join(chosen, "reg_*.idx"))):
            try:
                with open(p) as fh:
                    m = json.load(fh)
            except (OSError, ValueError):
                continue
            total += int(m.get("n_records", 0) or 0)
            if not dbs:
                dbs = _dbs(m)
        return ({"n_records": total, "n_indels": None, "databases": dbs}
                if total > 0 else None)
    except Exception:  # noqa: BLE001 - a count is optional; never break the report
        return None


def _run_lacks_registry(result_dir, meta):
    """Whether the run's index has no Tier-0 registry, so that its indel post-analysis
    wrote no SNP+indel co-occurrence table: told from the run's results and the install
    it ran in, never from a registry this report does not find. False when the result
    folder holds a ``*indel_snp_cooc.tsv`` (the post-analysis writes one per chromosome,
    its header at least, whenever the registry is there), and when the folder is not in
    an install holding the run's indel map (``Dictionaries/log_indels_<vcf>`` beside
    ``Results/``): a copy of the results read elsewhere, whose report then keeps the
    neutral wording. True when that install holds no ``registry_<vcf>``."""
    try:
        vcf = meta.get("vcf_name")
        if not result_dir or not vcf or meta.get("reference_only"):
            return False
        if glob.glob(os.path.join(result_dir, "*indel_snp_cooc.tsv")):
            return False
        dict_dir = os.path.join(result_dir, "..", "..", "Dictionaries")
        return (os.path.isdir(os.path.join(dict_dir, f"log_indels_{vcf}"))
                and not os.path.isdir(os.path.join(dict_dir, f"registry_{vcf}")))
    except Exception:  # noqa: BLE001 - a sentence is optional; never break the report
        return False


def panel_and_variants_note(dataset_counts, variant_count=None):
    """Panel size + database variant count for the 'Variants included' row.

    Prefers the registry's GENOTYPED ``sample_count`` (``variant_count['databases']``)
    over the samplesID-derived ``dataset_counts`` -- the latter can over-list
    individuals relative to the AC/AN denominator. Appends the search-usable SNP
    variant count when known. Returns "" when nothing is available."""
    counts = None
    if variant_count and variant_count.get("databases"):
        counts = {k: v for k, v in variant_count["databases"].items() if v}
    if not counts:
        counts = dataset_counts or {}
    if not counts:
        return ""
    total = sum(counts.values())
    if total <= 0:
        return ""
    parts = ", ".join(f"{lbl} n={n:,}" for lbl, n in sorted(counts.items()))
    per_ds = f" ({parts})" if len(counts) > 1 else ""
    lead = f" Panel: <strong>{total:,}</strong> individuals{per_ds}."
    n_snp = variant_count.get("n_records") if variant_count else None
    n_indel = variant_count.get("n_indels") if variant_count else None
    if n_snp:
        # SNPs come from the registry; indels from the separate indel index. Show
        # BOTH counts as searched when the indel count is KNOWN (build-time
        # manifest) -- including a genuine 0 for a SNP-only database; when the
        # indel count is UNKNOWN (n_indel is None: legacy install / idx fallback)
        # state indels are also searched without inventing a number. Fully
        # database-agnostic -- nothing here assumes a particular panel.
        if n_indel is not None:
            lead += (
                f" The database contributes <strong>{n_snp:,}</strong> SNPs and "
                f"<strong>{n_indel:,}</strong> indels, all searched."
            )
        else:
            lead += (
                f" The database contributes <strong>{n_snp:,}</strong> SNPs; "
                "insertions/deletions from the same panel are also searched."
            )
    return lead


# --------------------------------------------------------------------------- #
# Plots (matplotlib -> in-memory figure -> base64 data URI)
# --------------------------------------------------------------------------- #
# SVG (vector) keeps every figure crisp at any zoom / print resolution -- IND-grade,
# publication-quality -- and is the SAME matplotlib drawing as the PNG, just not
# rasterized. Text is emitted as vector OUTLINES (svg.fonttype='path'), i.e. the
# glyphs are embedded as paths taken from the exact font matplotlib used, so the
# figure renders byte-identically in any browser/viewer with NO font dependency
# (no fallback-font substitution). Flip _FIG_FORMAT to "png" to fall back to raster.
_FIG_FORMAT = "svg"
matplotlib.rcParams["svg.fonttype"] = "path"  # embed text as vector outlines


def _fig_to_data_uri(fig, dpi=120):
    buf = io.BytesIO()
    if _FIG_FORMAT == "svg":
        fig.savefig(buf, format="svg", bbox_inches="tight")
        plt.close(fig)
        encoded = base64.b64encode(buf.getvalue()).decode()
        return f"data:image/svg+xml;base64,{encoded}"
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    encoded = base64.b64encode(buf.getvalue()).decode()
    return f"data:image/png;base64,{encoded}"


def _placeholder_uri(message):
    """A tiny figure that says a plot could not be drawn (never fails the run)."""
    try:
        fig, ax = plt.subplots(figsize=(6, 1.6))
        ax.axis("off")
        ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=11, wrap=True)
        return _fig_to_data_uri(fig, dpi=90)
    except Exception:  # pragma: no cover - graphics totally unavailable
        # 1x1 transparent PNG
        return (
            "data:image/png;base64,"
            "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mNk"
            "+M9QDwADhgGAWjR9awAAAABJRU5ErkJggg=="
        )


def _cfd_style_scatter(
    sub, score_key, ref_key, alt_key, xlabel, title,
    score_name="CFD", maf_col=None, samp_col=None, rsid_col=None, log_y=False,
    drawn=None,
):
    """The CRISPRme-paper CFD/CRISPR-Bulge scatter, adapted from
    CRISPRme_plots.py:plot_with_CFD_score (~L347).

    Generalized over the score family: ``score_key`` / ``ref_key`` / ``alt_key``
    are the resolved combined/REF/ALT score-column names (CFD or CRISPR-Bulge), and
    ``maf_col`` / ``samp_col`` / ``rsid_col`` are the resolved allele-frequency /
    samples / rsID column names for that same projection. ``score_name`` is the
    y-axis / annotation label ("CFD" or "CRISPR-Bulge").

    ``sub`` is an ALREADY-ORDERED (top-first) top-N frame. Red REF points and
    blue ALT points, both sized by allele frequency; gray arrows connect the
    ref->alt pair for the same site; the top-ranked off-target is annotated with
    its rsID. Returns a base64 data URI.

    ``log_y`` draws the score on a log10 y-axis instead of the linear 0-1 one, with the
    sensitive operating point as a labelled line and the exact zeros on a marked floor
    (cb_operating_point.draw_log_score_axis). It is for CRISPR-Bulge, whose operating
    point is 1.9e-4: on the linear axis every point of a genome-wide run lies on the
    bottom rule. CFD keeps the linear 0-1 axis -- it is calibrated and uses the range.

    ``drawn``, when a dict is passed, is filled with what the figure ACTUALLY shows --
    ``{"zeros": bool}``, whether this panel has a shaded "= 0" band -- so the caller's
    caption describes this panel rather than every panel (see _cb_log_caption).
    """
    work = sub.reset_index(drop=True).copy()
    n = len(work)
    if n == 0:
        raise ValueError("no rows to plot")
    work["_index"] = np.arange(1, n + 1)

    # min-AF across a multi-SNP haplotype; -1 => AF unknown (CRISPRme_plots.py:54-60)
    if maf_col and maf_col in work.columns:
        af = work[maf_col].astype(str).str.split(",").apply(
            lambda toks: min(
                [float(t) for t in toks if _num_ok(t)] or [-1.0]
            )
        )
    else:
        af = pd.Series([-1.0] * n)
    work["AF"] = pd.to_numeric(af, errors="coerce").fillna(-1.0)

    if samp_col and samp_col in work.columns:
        _samp = work[samp_col].astype(str)
        has_var = _samp.str.len().gt(1) & ~_samp.str.lower().isin(
            ["nan", "na", "n", "."]
        )
    else:
        has_var = pd.Series([False] * n)
    work["_has_variant"] = has_var.values

    # point sizes (CRISPRme_plots.py:70-80)
    work["plot_AF"] = np.where(
        work["AF"] >= 0,
        np.sqrt(np.clip(work["AF"], 0, None) * 1000 + 0.001 * 1000) + 6.0,
        np.where(work["_has_variant"], 12.0, np.nan),
    )
    # marker sizes must be finite: a reference off-target (no AF, no variant) gets
    # NaN above, which would crash fig.savefig (reference-only runs). NaN -> a small
    # visible marker.
    work["plot_AF"] = np.nan_to_num(np.asarray(work["plot_AF"], dtype=float), nan=6.0)
    work["ref_AF"] = np.sqrt(np.clip(1 - work["AF"], 0, None) * 1000)

    y_ref = _to_float_series(work[ref_key]) if ref_key in work.columns else None
    y_alt = _to_float_series(work[alt_key]) if alt_key in work.columns else None
    # fall back to the combined score column if REF/ALT variants are missing
    y_combined = _to_float_series(work[score_key]) if score_key in work.columns else None
    if y_ref is None:
        y_ref = y_combined
    if y_alt is None:
        y_alt = y_combined
    # nothing scoreable in [0,1] (e.g. the -1 sentinel for a non-CFD-regime nuclease)
    # -> raise so the caller renders a labeled placeholder, not an empty off-axis plot.
    _yr = y_ref if y_ref is not None else pd.Series([], dtype=float)
    _ya = y_alt if y_alt is not None else pd.Series([], dtype=float)
    if not (_in_range(_yr).notna().any() or _in_range(_ya).notna().any()):
        raise ValueError(f"no valid {score_name} score to plot")

    # On the log axis only the real scores are drawn: the -1 not-scored sentinel is NOT a
    # score of 0 and must not land on the zero floor (on the linear axis it simply fell
    # outside ylim(0, 1) and was invisible). Then the exact zeros -- the model's float32
    # output underflowing, ~4% of the rows of a genome-wide run -- are clipped UP to the
    # axis floor so that they are drawn, inside a band the legend names as "0", instead of
    # being dropped by the log transform without a word.
    log_axis = log_handles = None
    zeros = False
    if log_y:
        y_ref, y_alt = _in_range(_yr), _in_range(_ya)
        zeros = bool((y_ref.fillna(1) <= 0).any() or (y_alt.fillna(1) <= 0).any())
    # what this panel shows, for the caller's caption: the band is drawn only when there
    # is a zero to put in it, so only then may the caption promise one
    if drawn is not None:
        drawn["zeros"] = zeros

    transparent_red = "#e5323280"
    transparent_blue = "#2b6cb080"

    plt.rcParams.update({"font.size": 8})
    fig, ax = plt.subplots(figsize=(8.0, 3.2))

    if log_y:
        log_axis, log_handles = cbop.draw_log_score_axis(
            ax, list(y_ref.dropna()) + list(y_alt.dropna()), zeros=zeros
        )
        y_ref, y_alt = y_ref.clip(lower=log_axis.floor), y_alt.clip(lower=log_axis.floor)

    ax.scatter(
        work["_index"], y_ref, s=work["ref_AF"], c=transparent_red, zorder=1,
        label="_ref",
    )
    ax.scatter(
        work["_index"], y_alt, s=work["plot_AF"], c=transparent_blue, zorder=2,
        edgecolors="black", linewidths=0.4, label="_alt",
    )
    ax.set_xscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"{score_name} score" + (" (log10)" if log_y else ""))
    ax.set_title(title)
    ax.set_xlim(0.9, max(1000, n))
    if not log_y:  # the log axis' limits come from draw_log_score_axis above
        ax.set_ylim(0, 1)

    # ref -> alt arrows (CRISPRme_plots.py:160-177)
    for x, yr, ya in zip(work["_index"], y_ref, y_alt):
        if pd.isna(yr) or pd.isna(ya):
            continue
        z = ya - yr
        if log_y:
            # on a log axis a pair moved by the same RATIO is moved by the same distance:
            # 1e-30 -> 1e-20 is ten decades, a long arrow, though ya - yr is 1e-20 and the
            # linear rule below would have called it no movement at all
            if abs(math.log10(ya) - math.log10(yr)) < 0.01:
                continue
        elif abs(z) < 1e-9:
            continue
        try:
            if log_y:
                # the linear form's +0.02/-0.04 trims and 0.02 head are lengths of a 0-1
                # axis: on a log axis they would swallow every arrow below 0.02 and place
                # the tail of the rest at a wrong score. annotate draws the head in
                # DISPLAY space from one data point to the other, so it is the same arrow
                # at any scale -- and a pair clipped to the floor has z == 0 and is
                # skipped above, as an unmoved pair was.
                ax.annotate(
                    "", xy=(x, ya), xytext=(x, yr), zorder=0,
                    arrowprops=dict(arrowstyle="->", color="gray", alpha=0.5, lw=0.6,
                                    shrinkA=1.5, shrinkB=1.5),
                )
            else:
                ax.arrow(
                    x, yr + 0.02, 0, z - 0.04,
                    color="gray",
                    head_width=(x * (10 ** 0.005 - 10 ** (-0.005))),
                    head_length=0.02, length_includes_head=True, zorder=0, alpha=0.5,
                )
        except (ValueError, FloatingPointError):
            continue

    # annotate top-ranked off-target with its rsID
    if rsid_col and rsid_col in work.columns:
        top_rsid = _first_non_na(work.iloc[0][rsid_col])
        top_y = y_alt.iloc[0] if pd.notna(y_alt.iloc[0]) else y_ref.iloc[0]
        if top_rsid and pd.notna(top_y):
            ax.annotate(
                f"top site: {top_rsid}",
                xy=(1, top_y),
                # a fixed offset in POINTS on the log axis: "+0.12 of the score" is a
                # distance of the 0-1 axis, which on a 40-decade one is no distance at all
                **(dict(xytext=(26, -26), textcoords="offset points") if log_y
                   else dict(xytext=(2.2, min(0.96, top_y + 0.12)))),
                fontsize=8,
                arrowprops=dict(arrowstyle="->", color="#333", lw=0.7),
            )

    # allele-frequency size legend (CRISPRme_plots.py:88-114)
    handles = [
        mlines.Line2D([], [], marker="o", linestyle="None", color="black",
                      markersize=math.sqrt(math.sqrt((v + 0.001) * 1000)), label=lab)
        for v, lab in ((1.0, "1"), (0.1, "0.1"), (0.01, "0.01"))
    ]
    # BELOW the axes, both of them (cb_operating_point.legend_below, the one placement of
    # every score panel): on the log axis the well-scoring sites are pressed into the top
    # band of the panel, which is where these two boxes used to sit. The entries are
    # unchanged -- on the log axis the sensitive threshold's line and (when there are any)
    # the zero band are named here too, so a reader can tell what the band at the bottom
    # of the axis means without the caption. legend_below lays the figure out itself
    # (tight_layout + room for the row), so nothing else may call tight_layout after it.
    cbop.legend_below(
        ax,
        size_handles=handles,
        series_handles=[
            mpatches.Patch(color=transparent_red, label="Reference"),
            mpatches.Patch(color=transparent_blue, label="Alternative (variant)"),
        ] + (log_handles or []),
        fontsize=7,
    )
    return _fig_to_data_uri(fig)


def _num_ok(tok):
    tok = str(tok).strip()
    if tok.lower() in _NA_TOKENS:
        return False
    try:
        float(tok)
        return True
    except ValueError:
        return False


def _cb_log_caption(score_label, zeros=True):
    """What the CRISPR-Bulge panels' log10 y-axis shows, for their caption.

    Says the things a reader cannot guess from the picture: the axis is log10, and the
    dashed line is the sensitive operating point (its value from cb_operating_point,
    never written here).

    ``zeros`` is whether THIS panel drew a site whose score is exactly 0 -- the flag
    _cfd_style_scatter hands back in its ``drawn`` dict, i.e. the one that decided
    whether draw_log_score_axis shaded the band and named it in the legend. Only then
    does the caption describe the band: a caption that promises a shaded band on a panel
    that has none sends the reader of a pre-IND report hunting for a feature of the
    figure that is not there.
    """
    caption = (
        f"The {score_label} axis is <b>log10</b>: this score's sensitive operating point "
        f"is {cbop.sensitive_label_html()} and most sites of a genome-wide run score far "
        "below it, so on a linear 0-1 axis they all collapse onto the bottom rule. The "
        "dashed line is that operating point. "
    )
    if zeros:
        return caption + (
            "A log axis cannot show 0, and the model's score underflows to exactly 0 for "
            "part of a run: those sites are drawn in the shaded band at the bottom of the "
            "axis, one decade below the smallest non-zero score and named in the legend, "
            "rather than dropped from the panel."
        )
    return caption + (
        "No site drawn here scored exactly 0, so this panel has no zero band at the "
        "bottom of the axis: every point is at its own score, and the axis starts one "
        "decade below the smallest of them."
    )


def plot_scatter_panels(df, cols, n=1000, include_crispr_bulge=False, df_cb=None):
    """Produce the key graphical-report scatter panels (section 2).

    Returns a list of (title, caption, data_uri). Panels:
      (a) top-N by CFD score
      (b) top-N by CFD DELTA = ALT CFD - REF CFD (largest variant increase first)
      (c) top-N by CRISPR-Bulge score               -- only when include_crispr_bulge is True
      (d) top-N by CRISPR-Bulge DELTA = ALT - REF    -- only when include_crispr_bulge is True
    So: CRISPR-Bulge computed -> 4 panels; CRISPR-Bulge absent -> 2 panels. Every panel is
    guarded; a failing panel yields a placeholder URI (never aborts).

    ``df_cb`` (default ``df``) is the frame the CRISPR-Bulge panels rank, as the
    CRISPR-Bulge table ranks its own: the carrier gate leaves a row out of the ranking by
    a score when the alignment that score belongs to is C1, and the two alignments of a
    row need not be the same one.
    """
    panels = []

    # candidate frames: drop on-/near-on-target rows (mm+b<=1), same as the tables
    # (build_report says so under the plots: top_exclusion_note)
    def _candidates(frame):
        if "mmb" in cols:
            return frame[_to_int_series(frame[cols["mmb"]]) > 1]
        return frame

    base = _candidates(df)
    base_cb = _candidates(df if df_cb is None else df_cb)
    n_shown = min(n, len(base))
    n_shown_cb = min(n, len(base_cb))

    # stable, as in select_top: tied rows keep the table's order, and a top-N that ends
    # inside a tie keeps the tie's first rows
    def _score_sorted(score_col, frame=None):
        frame = base if frame is None else frame
        s = _to_float_series(frame[score_col]).fillna(-1.0)
        return frame.assign(_s=s).sort_values("_s", ascending=False, kind="stable").head(n)

    def _delta_sorted(alt_col, ref_col, frame=None):
        frame = base if frame is None else frame
        delta = _to_float_series(frame[alt_col]) - _to_float_series(frame[ref_col])
        return (
            frame.assign(_delta=delta)
            .sort_values("_delta", ascending=False, na_position="last", kind="stable")
            .head(n)
        )

    # (a) by CFD score
    cfd_score = cols.get("cfd", "")
    cfd_ref = cols.get("cfd_ref", "")
    cfd_alt = cols.get("cfd_alt", "")
    try:
        uri = _cfd_style_scatter(
            _score_sorted(cfd_score), cfd_score, cfd_ref, cfd_alt,
            xlabel="Candidate off-target site (ranked by CFD)",
            title=f"Top {n_shown} candidates by CFD score",
            score_name="CFD",
            maf_col=cols.get("maf"), samp_col=cols.get("samples"),
            rsid_col=cols.get("rsid"),
        )
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: CFD scatter unavailable: {exc}\n")
        uri = _placeholder_uri("CFD scatter unavailable")
    panels.append((
        "By CFD score",
        "Candidate off-targets ranked by CFD (log x). Red = reference, blue = "
        "variant-created (sized by allele frequency); gray arrows connect the "
        "reference->variant pair for the same site; the top site is labeled with "
        "its rsID.",
        uri,
    ))

    # (b) by CFD DELTA -- only when the REF/ALT CFD columns exist
    if "cfd_ref" in cols and "cfd_alt" in cols:
        try:
            uri = _cfd_style_scatter(
                _delta_sorted(cfd_alt, cfd_ref), cfd_score, cfd_ref, cfd_alt,
                xlabel="Candidate off-target site (ranked by variant effect ALT-REF)",
                title=f"Top {n_shown} by variant-induced CFD increase (ALT-REF)",
                score_name="CFD",
                maf_col=cols.get("maf"), samp_col=cols.get("samples"),
                rsid_col=cols.get("rsid"),
            )
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"generate-report: CFD delta scatter unavailable: {exc}\n")
            uri = _placeholder_uri("CFD delta scatter unavailable")
        panels.append((
            "By variant effect (CFD ALT - REF delta)",
            "Same axes, re-ranked by the variant-induced CFD change (ALT-REF, "
            "descending): the variants that most raise the CFD score come first, "
            "foregrounding the risk-relevant variant-created sites.",
            uri,
        ))

    # (c) + (d) CRISPR-Bulge, only when computed
    if include_crispr_bulge:
        cr_score = cols.get("crispr_bulge", "")
        cr_ref = cols.get("crispr_bulge_ref", "")
        cr_alt = cols.get("crispr_bulge_alt", "")
        cr_maf = cols.get("crispr_bulge_maf")
        cr_samp = cols.get("crispr_bulge_samples")
        cr_rsid = cols.get("crispr_bulge_rsid")

        # (c) by the ML scorer (CRISPR-Bulge)
        _sl = scorer_label()
        # what the panel drew, for its caption: an unmade panel (the except below) has
        # no band either, so the empty dict's False is the right answer there too
        drawn = {}
        try:
            uri = _cfd_style_scatter(
                _score_sorted(cr_score, base_cb), cr_score, cr_ref, cr_alt,
                xlabel=f"Candidate off-target site (ranked by {_sl})",
                title=f"Top {n_shown_cb} candidates by {_sl} score",
                score_name=_sl,
                maf_col=cr_maf, samp_col=cr_samp, rsid_col=cr_rsid,
                log_y=True,  # see _cb_log_caption: the operating point is 1.9e-4
                drawn=drawn,
            )
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"generate-report: {_sl} scatter unavailable: {exc}\n")
            uri = _placeholder_uri(f"{_sl} scatter unavailable")
        panels.append((
            f"By {_sl} score",
            f"Independent {_sl} scoring model, ranked by {_sl} score. Included "
            f"because {_sl} scores were computed for this run. "
            + _cb_log_caption(_sl, zeros=bool(drawn.get("zeros"))),
            uri,
        ))

        # (d) by ML-scorer DELTA -- only when the REF/ALT columns exist
        if "crispr_bulge_ref" in cols and "crispr_bulge_alt" in cols:
            drawn = {}
            try:
                uri = _cfd_style_scatter(
                    _delta_sorted(cr_alt, cr_ref, base_cb), cr_score, cr_ref, cr_alt,
                    xlabel="Candidate off-target site (ranked by variant effect ALT-REF)",
                    title=f"Top {n_shown_cb} by variant-induced {_sl} increase (ALT-REF)",
                    score_name=_sl,
                    maf_col=cr_maf, samp_col=cr_samp, rsid_col=cr_rsid,
                    log_y=True,
                    drawn=drawn,
                )
            except Exception as exc:  # noqa: BLE001
                sys.stderr.write(
                    f"generate-report: {_sl} delta scatter unavailable: {exc}\n"
                )
                uri = _placeholder_uri(f"{_sl} delta scatter unavailable")
            panels.append((
                f"By variant effect ({_sl})",
                "The same ref/alt scatter as for the CFD score above, now with "
                f"{_sl} on the y-axis, "
                f"re-ranked by the variant-induced {_sl} change (ALT-REF, "
                "descending): the population variants that most raise the "
                f"independent {_sl} cleavage score come first. Included because "
                f"{_sl} scores were computed for this run. "
                + _cb_log_caption(_sl, zeros=bool(drawn.get("zeros"))),
                uri,
            ))

    return panels


def plot_population(df, cols, sample_superpop, sample_dataset=None):
    """SECTION 3: SIMPLIFIED population view at the run's SELECTED parameters.

    Two panels over the FULL result set (no per-total-mm faceting):
      left  : reference vs variant-created off-target counts
      right : among variant-created, one bar per superpopulation (or per
              dataset when superpop mapping is unavailable).
    """
    variant, reference, _ontarget = partition_masks(df, cols)
    variant_mask = variant
    n_variant = int(variant_mask.sum())
    # OFF-TARGETS only: exclude the on-target (mm+b==0) from the reference bar --
    # the chart counts off-targets, and the on-target is not one (canonical
    # partition: reference + variant + on-target == total).
    n_reference = int(reference.sum())

    group_counts = {}
    use_superpop = bool(sample_superpop)
    _ds = sample_dataset or {}  # native per-db provenance (dynamic; see load_sample_dataset)
    samples_col = cols.get("samples")
    if samples_col and samples_col in df.columns:
        for raw in df.loc[variant_mask, samples_col].astype(str):
            if _is_na(raw):
                continue
            seen = set()
            for sid in raw.split(","):
                sid = sid.strip()
                if _is_na(sid):
                    continue
                if use_superpop:
                    # keep the superpopulation axis pure: a sample with no
                    # superpop mapping goes to "unknown", NOT a dataset name (which
                    # would read as if a dataset were a superpopulation). With the
                    # samplesID-glob fix this fallback is rarely hit.
                    grp = sample_superpop.get(sid) or "unknown"
                else:
                    grp = _ds.get(sid) or _dataset_of(sid)  # native provenance
                seen.add(grp)
            for grp in seen:
                group_counts[grp] = group_counts.get(grp, 0) + 1

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8))

    ax1.bar(
        ["reference", "variant-created"],
        [n_reference, n_variant],
        color=["#a0aec0", "#dd6b20"],
    )
    ax1.set_ylabel("number of off-targets")
    ax1.set_title("Reference vs variant-created")
    for i, val in enumerate([n_reference, n_variant]):
        ax1.text(i, val, f"{val:,}", ha="center", va="bottom", fontsize=9)

    if group_counts:
        labels = sorted(group_counts, key=lambda k: (-group_counts[k], k))
        values = [group_counts[k] for k in labels]
        ax2.bar(labels, values, color="#2b6cb0")
        ax2.set_ylabel("variant-created off-targets")
        title = "By superpopulation" if use_superpop else "By dataset (provenance)"
        ax2.set_title(title)
        if len(labels) > 4:
            ax2.tick_params(axis="x", rotation=45)
    else:
        ax2.axis("off")
        ax2.text(
            0.5, 0.5,
            "No per-population breakdown\n(no sample IDs / mapping available)",
            ha="center", va="center", fontsize=10,
        )
    fig.tight_layout()
    return _fig_to_data_uri(fig)


# --------------------------------------------------------------------------- #
# SECTION 4: recommended validation panel
# --------------------------------------------------------------------------- #
def select_worstcase_panel(df, cols, cap=PANEL_CAP):
    """Return the rows for the HYBRID worst-case top-100 validation panel (sec 4).

    Every PERFECT match (mm+b==0) is placed at the TOP of the panel first -- a
    candidate cut site with no a-priori on/off-target distinction, never dropped.
    The OFF-TARGET rows are then selected in two stages (over the off-target set):

    1. HARD-INCLUDE every site flagged by the sensitive model OR close by sequence OR
       a high-CFD site (within CFD's defensible reach) OR a pure bulge: ``CRISPR-Bulge >=
       the sensitive default`` (95%-recall benchmark threshold, when computed) OR ``mm+bulges <= PANEL_FLOOR_MMB (2)`` OR
       ``CFD >= PANEL_RESCUE_CFD (0.2) at 0 bulges`` OR ``CFD >= PANEL_HIGH_CFD (0.5) at
       1 bulge`` OR a PURE-BULGE site (0 mismatches, >=1 bulge). These are always kept; if
       the hard-includes already exceed ``cap`` we keep them all (a flagged / low-edit-
       distance / high-CFD / clean-bulge site is never dropped). The CFD rescue is sensitive
       off-bulge (>= 0.2 at 0 bulges) but requires HIGH CFD (>= 0.5) on single-bulge sites,
       where CFD is an extrapolation; the pure-bulge floor exists because >=2-bulge
       off-targets have NO ML score (out of the CRISPR-Bulge domain) and only an
       uncalibrated CFD extrapolation, so a clean bulged site must not be de-prioritized
       by a missing/low score.
    2. FILL the remaining slots up to ``cap`` by worst-case severity. Each site
       is ranked independently by every available metric in
       ``PANEL_WORSTCASE_METRICS``: CFD (desc), CRISPR-Bulge (desc; only when computed)
       and mm+bulges (asc, fewer = closer sequence = worse); rank 1 == worst. A
       site's SEVERITY is the BEST (minimum) rank across its available metrics,
       so a site that is worst by ANY single metric floats up. Fill sites are
       taken by ascending severity; ties are broken by CFD desc -> CRISPR-Bulge desc ->
       mm+b asc.

    There is NO variant-created quota: variant-created sites qualify through the
    same floors/ranks as reference sites. Returns the selected sub-frame (original
    columns): hard-includes first (severity-ordered), then the fill (also
    severity-ordered).
    """
    _variant, _reference, ontarget = partition_masks(df, cols)
    # Perfect matches (0 mismatch + 0 bulge) are candidate cut sites with no
    # a-priori on/off-target distinction -- ALWAYS include every one, at the TOP of
    # the panel, never subject to the cap (a perfect-match off-target cuts as
    # efficiently as the intended site and must be validated).
    perfect = df[ontarget].copy()
    offt = df[~ontarget].copy()
    if len(offt) == 0:
        return perfect

    cfd = (
        _to_float_series(offt[cols["cfd"]]).fillna(-1.0)
        if "cfd" in cols else pd.Series(-1.0, index=offt.index)
    )
    crispr_bulge = (
        _to_float_series(offt[cols["crispr_bulge"]])
        if "crispr_bulge" in cols else pd.Series(np.nan, index=offt.index)
    )
    mmb = (
        _to_int_series(offt[cols["mmb"]])
        if "mmb" in cols else pd.Series(10 ** 6, index=offt.index)
    )
    # unparseable mmb -> -1 (from _to_int_series); clamp to a large sentinel so it is
    # neither hard-included (mmb <= floor) nor ranked most-severe (mmb asc rank=1)
    mmb = mmb.where(mmb >= 0, 10 ** 6)
    # mismatches + bulges counts, for the PURE-BULGE hard-include floor below
    mm_cnt = (
        _to_int_series(offt[cols["mm"]]).where(lambda s: s >= 0, 10 ** 6)
        if "mm" in cols else pd.Series(10 ** 6, index=offt.index)
    )
    bulge_cnt = (
        _to_int_series(offt[cols["bulges"]]).where(lambda s: s >= 0, 0)
        if "bulges" in cols else pd.Series(0, index=offt.index)
    )
    has_crispr_bulge = ((crispr_bulge >= 0) & (crispr_bulge <= 1)).any()

    # per-metric ranks (rank 1 == worst). ascending flag flips per direction:
    #   desc metric -> higher is worse -> rank ascending=False
    #   asc  metric -> lower  is worse -> rank ascending=True
    series_by_key = {"cfd": cfd, "crispr_bulge": crispr_bulge, "mmb": mmb}
    rank_frames = []
    for key, direction in PANEL_WORSTCASE_METRICS:
        if key == "crispr_bulge" and not has_crispr_bulge:
            continue  # CRISPR-Bulge absent -> this metric does not contribute
        s = series_by_key.get(key)
        if s is None:
            continue
        ascending = direction == "asc"
        rank_frames.append(s.rank(method="min", ascending=ascending))

    if rank_frames:
        # severity = BEST (minimum) available rank across the contributing metrics
        severity = pd.concat(rank_frames, axis=1).min(axis=1)
    else:
        severity = pd.Series(1.0, index=offt.index)

    # STAGE 1: hard-includes -- always kept, even past the cap. Two tiers:
    #   RELIABLE: flagged by the sensitive model (CRISPR-Bulge >= sensitive default, when computed) OR
    #   close by sequence (mm+b <= floor) OR a high-CFD site within CFD's defensible reach
    #   (CFD >= rescue at 0 bulges, where CFD is reliable; OR high CFD >= PANEL_HIGH_CFD at
    #   exactly 1 bulge, where CFD is an extrapolation so only high-confidence calls rescue)
    #   OR a clean PURE-BULGE site (0 mismatches, >=1 bulge).
    #   DEMOTED: a >=2-bulge site high by CFD ONLY. CFD on a >=2-bulge alignment is an
    #   UNCALIBRATED EXTRAPOLATION that over-calls, and CRISPR-Bulge is N/A there (see METHODS
    #   and the off-target risk card), so we cannot vouch for the score. We DO NOT drop these
    #   -- a >=2-bulge off-target could still be real (the validation benchmark simply has no
    #   >=2-bulge examples, so it is UNKNOWN, and the user must decide what to assay) -- but we
    #   RANK them AFTER every reliable site so the trustworthy candidates come first.
    import cb_operating_point as cbop
    _cb_sensitive_thr = cbop.sensitive_threshold()
    cb_flagged = (
        (crispr_bulge >= _cb_sensitive_thr) if has_crispr_bulge
        else pd.Series(False, index=offt.index)
    )
    pure_bulge = (mm_cnt == 0) & (bulge_cnt >= 1)
    reliable_hard = (
        cb_flagged
        | (mmb <= PANEL_FLOOR_MMB)
        | ((cfd >= PANEL_RESCUE_CFD) & (bulge_cnt == 0))
        | ((cfd >= PANEL_HIGH_CFD) & (bulge_cnt == 1))
        | pure_bulge
    )
    demoted_hard = (cfd >= PANEL_HIGH_CFD) & (bulge_cnt >= 2) & ~reliable_hard
    hard_mask = reliable_hard | demoted_hard

    # OBSERVED priority: a site supported by >=1 real individual (a reference site,
    # present in every genome; or a variant site with >=1 named carrier) is a
    # GENUINE haplotype, not a worst-case reconstruction -- worth prioritizing for
    # validation. It enters ONLY as the first tie-break AFTER worst-case severity,
    # so an observed site floats above an equally-severe reconstructed one without
    # ever displacing a strictly-worse (higher-severity) site: worst-case coverage
    # is preserved. On a sites-only panel every site is un-observed -> no effect.
    if "origin" in cols and cols["origin"] in offt.columns:
        _is_ref = offt[cols["origin"]].astype(str).str.strip().str.lower().eq("ref")
    else:
        _is_ref = pd.Series(False, index=offt.index)
    if "samples" in cols and cols["samples"] in offt.columns:
        _has_carrier = offt[cols["samples"]].map(lambda s: _count_samples(s) > 0)
    else:
        _has_carrier = pd.Series(False, index=offt.index)
    observed = (_is_ref | _has_carrier).astype(bool)

    ordered = offt.assign(
        _severity=severity, _cfd=cfd, _crispr_bulge=crispr_bulge.fillna(-1.0), _mmb=mmb,
        _hard=hard_mask, _demoted=demoted_hard, _observed=observed,
    ).sort_values(
        # hard-includes first; among them the DEMOTED >=2-bulge-CFD-only sites rank LAST
        # (kept, never dropped, but lower-confidence); then worst-case severity, the OBSERVED
        # (real-carrier) tie-break, then CFD/CRISPR-Bulge/mm+b.
        ["_hard", "_demoted", "_severity", "_observed", "_cfd", "_crispr_bulge", "_mmb"],
        ascending=[False, True, True, False, False, False, True],
    )

    n_hard = int(hard_mask.sum())
    # if the hard-includes already exceed the cap keep them ALL; otherwise fill
    keep = max(cap, n_hard)
    drop = ["_severity", "_cfd", "_crispr_bulge", "_mmb", "_hard", "_demoted", "_observed"]
    off_panel = ordered.head(keep).drop(columns=drop)
    # prepend the perfect matches (disjoint from off_panel by construction)
    if len(perfect):
        return pd.concat([perfect, off_panel])
    return off_panel


def _perfect_match_sites(df, ontarget, cols):
    """The distinct perfect matches (0 mm + 0 bulge) among ``df``'s ``ontarget`` rows, one
    per guide and locus (in a MULTI-guide run each guide has its own on-target), and their
    number by guide: (sites, by_guide)."""
    perfect_sites = []
    perfect_by_guide = {}
    if bool(ontarget.any()):
        seen = set()
        gcol = cols.get("guide")
        for _, r in df[ontarget].iterrows():
            c = str(r[cols["chrom"]]) if "chrom" in cols else "?"
            p = str(r[cols["pos"]]) if "pos" in cols else "?"
            s = str(r[cols["strand"]]) if "strand" in cols else ""
            g = str(r[gcol]) if gcol and gcol in df.columns else ""
            # origin (ref vs variant-created) + MAF distinguish a UNIVERSAL reference
            # perfect match from a RARE variant-created one in the banner.
            o = (str(r[cols["origin"]]).strip().lower()
                 if "origin" in cols and cols["origin"] in df.columns else "")
            m = (_min_maf(r[cols["maf"]])
                 if "maf" in cols and cols["maf"] in df.columns else None)
            # dedup per (guide, locus): in a MULTI-guide run each guide has its own
            # on-target -- ambiguity is per-guide, not across guides.
            if (g, c, p, s) not in seen:
                seen.add((g, c, p, s))
                perfect_sites.append(
                    {"guide": g, "chrom": c, "pos": p, "strand": s,
                     "origin": o, "maf": m}
                )
                perfect_by_guide[g] = perfect_by_guide.get(g, 0) + 1
    return perfect_sites, perfect_by_guide


def build_validation_panel(df, cols, demoted=None, demoted_cb=None):
    """Compute candidate counts at CFD / edit-distance thresholds and the
    worst-case suggested panel. Returns a dict for rendering.

    Counting is over the OFF-TARGET set (on-target row mm+b==0 excluded), so
    thresholds report actionable candidates for a confirmation panel. The FULL
    threshold table is kept (CFD>= {0.5,0.2,0.05}, mm+b<= {1,2,3,4}, and
    variant-created counts); the suggested tier is the worst-case top-100.

    ``demoted`` / ``demoted_cb`` (gate_demoted, over ``df``): the rows the carrier gate
    ranks after every other one, by their highest-CFD and their highest-CRISPR-Bulge
    alignment. The search's totals (its off-targets, perfect matches and variant-created
    off-targets, as the Section-1 matrix and run_manifest.json count them) are of every
    row; the CFD and edit-distance thresholds, their downloads, the panel and the
    perfect-match banner leave the ``demoted`` rows out, as the risk card's CFD bands do,
    and the CRISPR-Bulge thresholds the ``demoted_cb`` ones, as its CRISPR-Bulge bands do.
    """
    every = df
    if demoted is not None and bool(demoted.any()):
        df = every[~demoted]
    cb_rows = every[~demoted_cb] if demoted_cb is not None and bool(demoted_cb.any()) else every
    variant, _reference, ontarget = partition_masks(df, cols)
    offt = df[~ontarget]  # off-targets only

    # Perfect matches (0 mm + 0 bulge): distinct candidate cut sites. With >1 there
    # is no a-priori on-target, so these drive the red warning banner + panel.
    perfect_sites, perfect_by_guide = _perfect_match_sites(df, ontarget, cols)

    # INDEX-ALIGNED sentinel fallbacks (mirror select_worstcase_panel): a length-0
    # Series here would make (cfd>=t)/(mmb<=t) length-0 and raise "wrong length"
    # (ValueError) that silently wipes the entire Section-4 validation panel for a
    # CRISPR-Bulge-only / mm+b-only / CFD-skipped run. Full-length sentinels -> empty tiers.
    cfd = _to_float_series(offt[cols["cfd"]]) if "cfd" in cols else pd.Series(-1.0, index=offt.index)
    mmb = _to_int_series(offt[cols["mmb"]]) if "mmb" in cols else pd.Series(10 ** 6, index=offt.index)
    cb_offt = offt if cb_rows is df else cb_rows[~partition_masks(cb_rows, cols)[2]]
    crispr_bulge = (
        _to_float_series(cb_offt[cols["crispr_bulge"]]) if "crispr_bulge" in cols
        else pd.Series(np.nan, index=cb_offt.index)
    )
    var_off = variant[~ontarget]

    # the search's totals, of every row
    if every is df:
        variant_all, ontarget_all, n_perfect_total = variant, ontarget, len(perfect_sites)
    else:
        variant_all, _reference_all, ontarget_all = partition_masks(every, cols)
        n_perfect_total = len(_perfect_match_sites(every, ontarget_all, cols)[0])
    offt_all = every[~ontarget_all]
    var_off_all = variant_all[~ontarget_all]
    cfd_all = (_to_float_series(offt_all[cols["cfd"]]) if "cfd" in cols
               else pd.Series(-1.0, index=offt_all.index))

    # Headline CFD tiers: the SAME cut points as the top risk card (0.5, 0.2). Each row
    # carries the all-gaps count (worst-case assay list) AND the <=1-gap count (the
    # calibrated subset the card reports), so the two sections reconcile at one threshold.
    # The wider 0.05 net is NOT a headline row -- it stays a bundled download
    # (build_tier_frames still iterates CFD_THRESHOLDS) and is surfaced in the panel note.
    _bulge_disp = (
        _to_int_series(offt[cols["bulges"]]).where(lambda s: s >= 0, 0)
        if "bulges" in cols else pd.Series(0, index=offt.index)
    )
    _le1_disp = (_bulge_disp <= 1)
    cfd_counts = [
        (t, int((cfd >= t).sum()), int(((cfd >= t) & _le1_disp).sum()))
        for t in PANEL_DISPLAY_CFD_THRESHOLDS
    ]
    cfd_wide_net = (0.05, int((cfd >= 0.05).sum()))  # download-only wide net (panel note)
    mmb_counts = [(t, int(((mmb >= 0) & (mmb <= t)).sum())) for t in MMB_THRESHOLDS]
    crispr_bulge_counts = (
        [(label, fkey, int(pred(crispr_bulge).sum()))
         for label, fkey, pred in _crispr_bulge_tier_specs()]
        if "crispr_bulge" in cols and ((crispr_bulge >= 0) & (crispr_bulge <= 1)).any() else []
    )

    n_variant = int(var_off_all.sum())
    n_variant_cfd = int((var_off_all & (cfd_all >= PANEL_VARIANT_CFD_MIN)).sum())

    has_crispr_bulge = crispr_bulge_computed(every, cols)
    # count of >=2-bulge off-targets the single-bulge ML model cannot score (rendered as
    # "-" = N/A); surfaced as a live figure in the panel note so a mostly-empty
    # CRISPR-Bulge column is explained rather than looking like missing data.
    n_ml_na = int((crispr_bulge == -1).sum()) if has_crispr_bulge else 0
    n_ot_total = int(len(crispr_bulge))
    # scorer-INDEPENDENT count of the DEMOTED panel tier -- surfaced in the panel note
    # even for a CFD-only run (n_ml_na above is 0 when CRISPR-Bulge was not computed,
    # so it cannot carry this disclosure on the default CFD-only path). This mirrors
    # select_worstcase_panel.demoted_hard EXACTLY: CFD >= floor AND >=2 bulges AND NOT
    # a clean pure-bulge (i.e. carrying >=1 mismatch). A high CFD there is an
    # uncalibrated over-call and CRISPR-Bulge is N/A, so the site is KEPT in the panel
    # but ranked last (never dropped). A clean 0-mismatch >=2-bulge site is excluded
    # here because it is a RELIABLE hard-include (pure-bulge rule), not demoted.
    _bulge_cnt_vp = (
        _to_int_series(offt[cols["bulges"]]).where(lambda s: s >= 0, 0)
        if "bulges" in cols else pd.Series(0, index=offt.index)
    )
    _mm_cnt_vp = (
        _to_int_series(offt[cols["mm"]]).where(lambda s: s >= 0, 10 ** 6)
        if "mm" in cols else pd.Series(10 ** 6, index=offt.index)
    )
    n_panel_demoted = int(
        ((cfd >= PANEL_HIGH_CFD) & (_bulge_cnt_vp >= 2) & (_mm_cnt_vp >= 1)).sum()
    )

    # hybrid worst-case top-100 panel
    panel_df = select_worstcase_panel(df, cols, cap=PANEL_CAP)
    panel_size = len(panel_df)
    # how many of the selected panel are variant-created
    if "not_in_ref" in cols and cols["not_in_ref"] in panel_df.columns:
        panel_variant = int(
            panel_df[cols["not_in_ref"]].astype(str).str.strip().str.lower().eq("y").sum()
        )
    else:
        panel_variant = 0

    # how many of the selected panel are OBSERVED in >=1 real individual -- matching
    # the Observed column: a reference site (universal), a variant site with >=1 named
    # carrier, or a single-variant site (guaranteed present in >=1 individual by AF>0).
    # NOT observed = a multi-variant combination with no carrier roster ("putative").
    panel_observed = None
    if _HAS_VARIANTS:
        _pref = (
            panel_df[cols["origin"]].astype(str).str.strip().str.lower().eq("ref")
            if "origin" in cols and cols["origin"] in panel_df.columns
            else pd.Series(False, index=panel_df.index)
        )
        _pcar = (
            panel_df[cols["samples"]].map(lambda s: _count_samples(s) > 0)
            if "samples" in cols and cols["samples"] in panel_df.columns
            else pd.Series(False, index=panel_df.index)
        )
        _psingle = (
            panel_df[cols["var_genome"]].map(lambda g: _count_variants(g) <= 1)
            if "var_genome" in cols and cols["var_genome"] in panel_df.columns
            else pd.Series(False, index=panel_df.index)
        )
        panel_observed = int((_pref | _pcar | _psingle).sum())

    # per-tier off-target subsets (for the bundled curated downloads + links).
    # Each entry: (logical tier key, display label, sub-frame). Only non-empty
    # tiers are bundled/linked (decided by the caller).
    tiers = build_tier_frames(df, cols, offt, variant, ontarget, cfd, mmb, crispr_bulge,
                              cb_offt=cb_offt, variant_created=offt_all[var_off_all.values])

    return {
        "cfd_counts": cfd_counts,
        "cfd_wide_net": cfd_wide_net,
        "crispr_bulge_counts": crispr_bulge_counts,
        "mmb_counts": mmb_counts,
        "n_variant": n_variant,
        "n_variant_cfd": n_variant_cfd,
        "n_offtarget": int((~ontarget_all).sum()),
        "has_crispr_bulge": has_crispr_bulge,
        "has_cfd": cfd_computed(df, cols),
        "n_ml_na": n_ml_na,
        "n_ot_total": n_ot_total,
        "n_panel_demoted": n_panel_demoted,
        "panel_size": panel_size,
        "panel_variant": panel_variant,
        "panel_observed": panel_observed,
        "panel_df": panel_df,
        "tiers": tiers,
        "n_perfect": len(perfect_sites),
        "perfect_sites": perfect_sites,
        # the search's perfect matches, the carrier gate's demoted ones too (the
        # off-target-count bridge, run_manifest.json)
        "n_perfect_total": n_perfect_total,
        # the rows the carrier gate leaves out of the thresholds and the panel, by the
        # highest-CFD and the highest-CRISPR-Bulge alignment (0 without the gate)
        "n_gate_demoted": int(demoted.sum()) if demoted is not None else 0,
        "n_gate_demoted_cb": int(demoted_cb.sum()) if demoted_cb is not None else 0,
        # per-guide multiplicity: the red "no unambiguous on-target" banner fires
        # only when a SINGLE guide has >= 2 perfect matches (a multi-guide run with
        # one perfect match each is normal, not ambiguous).
        "max_perfect_per_guide": (
            max(perfect_by_guide.values()) if perfect_by_guide else 0
        ),
        "n_guides_with_perfect": len(perfect_by_guide),
    }


def _tier_filename(key):
    """Canonical bundled filename for a per-tier subset (curated TSV)."""
    if key == "panel":
        return PANEL_TOP100_NAME
    if key.startswith("cfd_"):
        return f"cfd_ge_{key.split('_', 1)[1]}.tsv"
    if key == "crispr_bulge_gt0":
        return "crispr_bulge_gt_0.tsv"
    if key.startswith("crispr_bulge_"):
        return f"crispr_bulge_ge_{key[len('crispr_bulge_'):]}.tsv"
    if key.startswith("mmb_"):
        return f"mmb_le_{key.split('_', 1)[1]}.tsv"
    return f"{key}.tsv"


def build_tier_frames(df, cols, offt, variant, ontarget, cfd, mmb, crispr_bulge=None,
                      cb_offt=None, variant_created=None):
    """Off-target subsets for each threshold tier (section-4 downloads).

    Returns a list of dicts ``{key, label, filename, df}`` for the CFD>= and
    mm+b<= tiers and the variant-created tier, over the OFF-TARGET set (on-target
    mm+b==0 excluded). ``cfd`` / ``mmb`` are the OFF-TARGET-aligned series already
    computed by the caller. Empty tiers are still returned; the caller skips
    bundling/linking empties. Sub-frames carry the ORIGINAL columns so the
    curated projection is applied uniformly at write time. ``cb_offt``: the
    off-targets the CRISPR-Bulge tiers are taken from (``crispr_bulge`` is aligned to
    it; ``offt`` when None), and ``variant_created`` the variant-created tier's rows
    (``offt``'s when None): build_validation_panel's, which the carrier gate leaves
    in each.
    """
    tiers = []
    var_off = variant[~ontarget]
    if cb_offt is None:
        cb_offt = offt
    for t in CFD_THRESHOLDS:
        sub = offt[(cfd >= t).values]
        tiers.append({
            "key": f"cfd_{t:.2f}",
            "label": f"CFD &ge; {t}",
            "filename": _tier_filename(f"cfd_{t:.2f}"),
            "df": sub,
        })
    if crispr_bulge is not None and "crispr_bulge" in cols and ((crispr_bulge >= 0) & (crispr_bulge <= 1)).any():
        for label, fkey, pred in _crispr_bulge_tier_specs():
            sub = cb_offt[pred(crispr_bulge).values]
            tiers.append({
                "key": fkey,  # internal key ('crispr_bulge_0.50' / 'crispr_bulge_gt0'); filenames stable
                "label": f"{scorer_label()} {label}",
                "filename": _tier_filename(fkey),
                "df": sub,
            })
    for t in MMB_THRESHOLDS:
        # mask invalid mmb (_to_int_series maps unparseable -> -1; -1 <= t would
        # falsely pull a garbage site into EVERY low-edit tier + the panel)
        sub = offt[((mmb >= 0) & (mmb <= t)).values]
        tiers.append({
            "key": f"mmb_{t}",
            "label": f"mismatches + bulges &le; {t}",
            "filename": _tier_filename(f"mmb_{t}"),
            "df": sub,
        })
    tiers.append({
        "key": "variant_created",
        "label": "variant-contributed off-target sites (variant-created)",
        "filename": "variant_created.tsv",
        "df": offt[var_off.values] if variant_created is None else variant_created,
    })
    return tiers


def render_validation_panel(
    vp, panel_tsv_name=None, tier_links=None, short_links=False, show_variant_row=True,
    raw_bundled=True,
):
    """Section 4 HTML: full threshold table + hybrid panel + methods note + the
    per-tier download table.

    ``panel_tsv_name`` (when given) is the bundled hybrid-panel filename.
    ``tier_links`` maps a tier key ("panel", "cfd_0.50", ..., "mmb_1", ...,
    "variant_created") to its bundled filename, so a Download column / link
    appears only for the tiers that were actually bundled (non-empty ones).

    ``short_links`` (default False, complete-search's own call site is
    unaffected): show the generic text "TSV" instead of the real filename
    for each per-threshold download link. The real filename is still the
    href, so the download itself is unchanged -- only the visible label
    shrinks. Added for assembly-search's combined report, whose bundled
    filenames carry a category prefix (`reconciled_cfd_ge_0.50.tsv`) long
    enough that showing it as the link text was the reason the CFD/CRISPR-Bulge/
    edit-distance threshold tables no longer fit three-per-row like
    complete-search's own report does.

    ``show_variant_row`` (default True): set False to omit the
    "Variant-created off-targets" / "...with CFD >=" rows -- assembly-search
    never runs with `--vcf`, so those are always a real, structural zero,
    not a meaningful "0 found this run"; showing a permanently-empty row
    reads as a real category that just happens to be absent, which it
    is not.

    ``raw_bundled`` (default True, as assembly-search's combined report bundles its
    complete results): whether the complete raw results are bundled. complete-search's
    slim report bundles them only under --report-full, and the methods note then says
    they are in the result folder.
    """
    tier_links = tier_links or {}

    def _tier_count_link(key, count):
        fname = tier_links.get(key)
        if not fname:
            # no bundled file: an empty tier (0) reads as a blank/missing value if
            # shown as a bare "0" -- label it as a genuine count of zero sites
            return "0 <span class='caption'>(none)</span>" if count == 0 else f"{count:,}"
        label = "TSV" if short_links else fname
        return (
            f"{count:,} &nbsp;<a class=\"tier-dl\" href=\"{_dl_href(fname)}\" "
            f"download>{_esc(label)}</a>"
        )

    # Each CFD row: all-gaps count (linked download) + the <=1-gap calibrated subset in a
    # parenthetical, so the panel reconciles with the top risk card at the SAME cut point.
    cfd_rows = "".join(
        f"<tr><td>CFD &ge; {t}</td><td class='num'>"
        f"{_tier_count_link(f'cfd_{t:.2f}', c_all)} "
        f"<span class='caption'>({c_le1:,} &le;1-gap)</span></td></tr>"
        for t, c_all, c_le1 in vp["cfd_counts"]
    )
    mmb_rows = "".join(
        f"<tr><td>mismatches + bulges &le; {t}</td><td class='num'>"
        f"{_tier_count_link(f'mmb_{t}', c)}</td></tr>"
        for t, c in vp["mmb_counts"]
    )
    # CRISPR-Bulge thresholds, symmetric with CFD (only when CRISPR-Bulge was computed)
    crispr_bulge_table_block = ""
    if vp.get("crispr_bulge_counts"):
        crispr_bulge_rows = "".join(
            f"<tr><td>{scorer_label()} {label}</td><td class='num'>"
            f"{_tier_count_link(fkey, c)}</td></tr>"
            for label, fkey, c in vp["crispr_bulge_counts"]
        )
        crispr_bulge_table_block = (
            '<div><table class="thr-table"><thead><tr>'
            f"<th>{scorer_label()} threshold</th><th>Candidates (download)</th></tr></thead>"
            f"<tbody>{crispr_bulge_rows}</tbody></table></div>"
        )
    metric_names = ["CFD (desc)"]
    if vp.get("has_crispr_bulge"):
        metric_names.append(f"{scorer_label()} (desc)")
    metric_names.append("mismatches+bulges (asc)")
    metric_list = ", ".join(metric_names)

    # C) EXPLICIT IN-REPORT METHODS NOTE (plain-language, using the real
    #    constants). Two hard-include floors, then fill by worst-case severity.
    metric_or = (
        f"CFD, {scorer_label()}, or mm+b" if vp.get("has_crispr_bulge") else "CFD or mm+b"
    )
    note = (
        f"How the panel was chosen (hybrid, ~{PANEL_CAP} sites &mdash; may be more "
        f"when many sites are hard-included). "
        f"First, every off-target that is FLAGGED by the sensitive model OR CLOSE by "
        f"sequence OR a HIGH-CFD site (within CFD&rsquo;s defensible reach) OR a CLEAN "
        f"BULGE is hard-included &mdash; specifically every site with {scorer_label()} "
        f"{cbop.sensitive_label_html()} (the sensitive default, when computed) OR mismatches+bulges &le; "
        f"{PANEL_FLOOR_MMB} OR CFD &ge; {PANEL_RESCUE_CFD} at 0 bulges (CFD is reliable "
        f"off-bulge) OR high CFD &ge; {PANEL_HIGH_CFD} at 1 bulge (rescued; CFD is an "
        f"extrapolation on bulges, so only high-confidence single-bulge calls qualify) "
        f"OR 0 mismatches with &ge;1 bulge. "
        f"These are always kept (if the hard-included sites already exceed {PANEL_CAP}, "
        f"they are all kept). The remaining slots up to {PANEL_CAP} are then filled by "
        f"worst-case severity: each site is ranked independently by "
        f"{metric_list}, and a site is prioritized if it is worst by ANY single "
        f"one of those metrics ({metric_or}) &mdash; so the highest-scoring "
        f"predicted cleavage sites AND the near-cognate low-edit-distance "
        f"sequences that scoring models can under-weight both surface. "
        f"<b>Off-targets needing &ge;2 bulges are outside both scoring models&rsquo; "
        f"validated domain</b>: {scorer_label()} does not score them (shown as "
        f"<code>-</code> = N/A) and CFD there is an uncalibrated extrapolation that "
        f"over-calls the score, so we cannot vouch for a high CFD at &ge;2 bulges. We "
        f"do NOT drop these sites &mdash; a &ge;2-bulge off-target can still be real "
        f"(the validation benchmark simply contains no &ge;2-bulge examples, so their "
        f"risk is UNKNOWN and only you can decide what to assay). Instead, a &ge;2-bulge "
        f"site that qualifies on CFD alone is KEPT in the panel but DEMOTED &mdash; "
        f"ranked after every reliable hard-include ({scorer_label()} {cbop.sensitive_label_html()}, close by "
        f"sequence, a high-CFD site within CFD&rsquo;s defensible reach, or a clean "
        f"0-mismatch bulge), so the trustworthy candidates come first and the "
        f"over-called ones sit at the end, flagged lower-confidence. "
        + (
            f"<b>In this run, {vp.get('n_panel_demoted', 0):,} CFD &ge; "
            f"{PANEL_HIGH_CFD} sites carry &ge;2 bulges alongside mismatches</b> "
            f"(an uncalibrated over-call, outside CFD&rsquo;s domain) &mdash; they are "
            f"kept in the panel but demoted to the end, and are also in the full CFD "
            f"&ge; {PANEL_HIGH_CFD} threshold download for independent review. "
            if vp.get("n_panel_demoted") else ""
        ) +
        f"The clean-bulge hard-include above guarantees a 0-mismatch bulged site is "
        f"never dropped for lack of a model score."
        + (
            " There is NO category quota: variant-created sites qualify through "
            "the same floors and ranks as reference sites."
            if show_variant_row else ""
        )
        + (
            " The full threshold table above, the per-threshold subset files, and the "
            "complete raw integrated results (bundled downloads) let the panel be reviewed "
            "or expanded for any assay budget." if raw_bundled else
            " The full threshold table above and the per-threshold subset files (bundled "
            "downloads), with the complete raw integrated results in the result folder "
            "(<code>--report-full</code>, or Include the full report on the web form, "
            "bundles them too), let the panel be reviewed or expanded for any assay budget."
        )
    )
    # A run that computed neither score (a nuclease of no SpCas9 family, a 5' PAM): every CFD
    # and CRISPR-Bulge count is 0, and every sentence about them reads as "no site at risk"
    # (cli5 D6), so the tables, the bridge and the note say what the panel is chosen by.
    no_score = not vp.get("has_cfd", True) and not vp.get("has_crispr_bulge")
    if no_score:
        note = (
            f"How the panel was chosen (~{PANEL_CAP} sites &mdash; may be more when many "
            f"sites are hard-included). With no score computed, every off-target with "
            f"mismatches+bulges &le; {PANEL_FLOOR_MMB}, and every one of 0 mismatches with "
            f"&ge;1 bulge, is hard-included and always kept; the remaining slots up to "
            f"{PANEL_CAP} go to the sites of fewest mismatches and bulges."
            + (
                " There is NO category quota: variant-created sites qualify through "
                "the same floors and ranks as reference sites."
                if show_variant_row else ""
            )
            + (
                " The edit-distance table above, its subset files, and the complete raw "
                "integrated results (bundled downloads) let the panel be reviewed or "
                "expanded for any assay budget." if raw_bundled else
                " The edit-distance table above and its subset files (bundled downloads), "
                "with the complete raw integrated results in the result folder "
                "(<code>--report-full</code>, or Include the full report on the web form, "
                "bundles them too), let the panel be reviewed or expanded for any assay "
                "budget."
            )
        )
    _panel_n = vp.get("panel_size", 0)
    _panel_dl_n = f"~{PANEL_CAP} sites" + (
        f", {_panel_n:,} here" if _panel_n > PANEL_CAP else ""
    )
    panel_dl = ""
    if panel_tsv_name:
        panel_dl = (
            f'<p><a class="download" href="{_dl_href(panel_tsv_name)}" download>'
            f"Recommended hybrid worst-case panel (TSV, {_panel_dl_n})"
            f"</a></p>"
        )
    # off-target-count bridge: show the total-sites minus perfect-match subtraction
    # so summing the Section-1 matrix (which includes perfect matches) reconciles. Of every
    # row, as the matrix: the carrier gate's demoted ones too (their row below).
    _np = int(vp.get("n_perfect_total", vp.get("n_perfect", 0)) or 0)
    _off_label = "Off-targets (on-target mm+b=0 excluded)"
    if _np > 0:
        _total_sites = vp["n_offtarget"] + _np
        _off_label = (
            f"Off-targets ({_total_sites:,} total sites &minus; {_np:,} perfect "
            f"match{'es' if _np != 1 else ''} = {vp['n_offtarget']:,})"
        )
    # panel can EXCEED PANEL_CAP because all hard-included sites are always kept
    _panel_hdr = f"Recommended panel &mdash; hybrid worst-case (~{PANEL_CAP} sites"
    if vp.get("panel_size", 0) > PANEL_CAP:
        _panel_hdr += f"; {vp['panel_size']:,} here &mdash; all hard-included sites kept"
    _panel_hdr += ")"
    _variant_rows = (
        f"<tr><td>Variant-created off-targets (Not_found_in_REF)</td><td class='num'>"
        f"{_tier_count_link('variant_created', vp['n_variant'])}</td></tr>"
        + ("" if no_score else
           f"<tr><td>&hellip; of those with CFD &ge; {PANEL_VARIANT_CFD_MIN}</td>"
           f"<td class='num'>{vp['n_variant_cfd']:,}</td></tr>")
    ) if show_variant_row else ""
    # the rows the carrier gate ranks after every other one (tier C1): in the totals above,
    # out of the thresholds, the panel and the risk card (build_validation_panel), by the
    # alignment of each score
    _cb_gate = bool(vp.get("crispr_bulge_counts"))
    if vp.get("n_gate_demoted"):
        _why_demoted = {
            "C1": "tier C1: no haplotype of the panel has the sequence of the row's "
                  "highest-CFD alignment",
            "C1+bound": "tier C1: no haplotype of the panel has the sequence of the row's "
                        "highest-CFD alignment; or C2 below the frequency bound: variants of "
                        "a sites-only dataset whose frequencies' product is under 1e-06, or "
                        "the rarest under 0.001",
            "bound": "tier C2 below the frequency bound: variants of a sites-only dataset "
                     "whose frequencies' product is under 1e-06, or the rarest under 0.001",
        }[vp.get("gate_demotes") or "C1"]
        _variant_rows += (
            "<tr><td>Ranked after every other row by the carrier gate (" + _why_demoted
            + "; their table follows the top-1000, in Section 6): counted above, left out "
            "of the CFD and edit-distance thresholds, the panel and the risk card"
            + ("&rsquo;s CFD bands" if _cb_gate else "")
            + f"</td><td class='num'>{vp['n_gate_demoted']:,}</td></tr>")
    if vp.get("n_gate_demoted_cb") and _cb_gate:
        _variant_rows += (
            f"<tr><td>&hellip; at the highest-{scorer_label()} alignment: left out of the "
            f"{scorer_label()} thresholds and the risk card&rsquo;s {scorer_label()} "
            f"bands</td><td class='num'>{vp['n_gate_demoted_cb']:,}</td></tr>")
    _panel_variant_note = (
        f" of the selected sites, <strong>{vp['panel_variant']:,}</strong> "
        "are variant-created."
    ) if show_variant_row else "."
    # observed = supported by >=1 real individual (reference site, or variant with
    # a named carrier). The panel already prefers these among equally-severe sites,
    # so surface the count as a prioritization cue for panel selection.
    _po = vp.get("panel_observed")
    if _po is not None:
        _panel_variant_note += (
            f" <strong>{_po:,}</strong> are observed in &ge;1 individual "
            "(a genuine haplotype &mdash; see the <code>Observed</code> column; "
            "these are prioritized in the ordering)."
        )
    # top-vs-bottom bridge: this panel is the ASSAY candidate list (all gaps, worst-case),
    # NOT the calibrated expected-true estimate shown in the top off-target risk card. The
    # CFD tiers use the SAME cut points as the card and reconcile the two gap scopes inline.
    _wide_t, _wide_n = vp.get("cfd_wide_net", (0.05, 0))
    _bridge = (
        "These are candidates to <strong>assay</strong>, enumerated worst-case over all gap "
        "counts; they are not predicted true off-targets. For the calibrated estimate of how "
        "many are likely to be real, see the off-target risk card at the top of this report. "
        "This panel is deliberately larger than that estimate, to bound the risk of missing a "
        "real off-target. The CFD tiers below use the <strong>same cut points as the card</strong> "
        "(&ge; 0.5, &ge; 0.2); each gives the all-gaps count with the &le;1-gap calibrated subset "
        "(the card&rsquo;s domain) in parentheses, so the two sections reconcile at one threshold. "
        + (f"A wider CFD &ge; {_wide_t} net ({_wide_n:,} sites) is included in the bundled "
           "downloads. " if _wide_n else
           # (an empty tier is not bundled)
           f"A wider CFD &ge; {_wide_t} net holds no site here. ")
        + "<strong>Recommended default panel:</strong> validate every "
        f"CRISPR-Bulge&ndash;flagged site ({cbop.sensitive_label_html()} &mdash; the sensitive "
        "operating point, the threshold that recovers ~95&#37; of validated off-targets on the "
        "40-guide held-out benchmark; higher recall is reachable but the list grows steeply), plus the "
        "high-CFD sites it misses (CFD &ge; 0.2 on no-bulge sites, where CFD is reliable, and "
        "high CFD &ge; 0.5 on single-bulge sites, where CFD is an extrapolation so only "
        "high-confidence calls are rescued), plus the perfect/near-perfect and "
        "functional / cancer-gene hits above &mdash; sized to your assay budget. On &ge;2-bulge "
        "sites both scores are out of their validated domain, so those stay listed but demoted "
        "(CRISPR-Bulge is N/A and CFD is an uncalibrated over-call). See the risk card and "
        "METHODS &sect;3.5.")
    cfd_table_block = (
        '<div>\n    <table class="thr-table"><thead><tr><th>CFD threshold</th><th>Candidates '
        '&mdash; all gaps (&le;1-gap calibrated)</th></tr></thead>\n'
        f'    <tbody>{cfd_rows}</tbody></table>\n  </div>'
    )
    _hard = (f"{scorer_label()} {cbop.sensitive_label_html()} OR mm+b &le; {PANEL_FLOOR_MMB}\n"
             f"      OR CFD &ge; {PANEL_RESCUE_CFD} at 0 bulges OR CFD &ge; {PANEL_HIGH_CFD} at 1 "
             f"bulge OR a clean\n      0-mismatch bulge; a &ge;2-bulge site high on CFD alone is "
             f"kept too but demoted to the end),\n      then fill up to {PANEL_CAP} by worst-case "
             f"severity across {metric_list}")
    if no_score:
        _bridge = (
            "These are candidates to <strong>assay</strong>, enumerated worst-case over all gap "
            f"counts; they are not predicted true off-targets. {NO_SCORE_NOTE}")
        cfd_table_block = f'<div><p class="caption">{NO_SCORE_NOTE}</p></div>'
        _hard = (f"mm+b &le; {PANEL_FLOOR_MMB} OR a clean 0-mismatch bulge), then fill up to "
                 f"{PANEL_CAP} by fewest mismatches+bulges")
    return f"""
<p class="caption">{_bridge}</p>
<div class="panel-grid">
  {cfd_table_block}
  {crispr_bulge_table_block}
  <div>
    <table class="thr-table"><thead><tr><th>Edit-distance threshold</th><th>Candidates (download)</th></tr></thead>
    <tbody>{mmb_rows}</tbody></table>
  </div>
</div>
<table class="thr-table" style="max-width:720px">
  <tbody>
    <tr><td>{_off_label}</td><td class="num">{vp['n_offtarget']:,}</td></tr>
    {_variant_rows}
    <tr class="panel-hi"><td><strong>{_panel_hdr}</strong><br>
      <span class="caption">hard-include ({_hard};{_panel_variant_note}</span></td>
      <td class="num"><strong>{_tier_count_link('panel', vp['panel_size'])}</strong></td></tr>
  </tbody>
</table>
{panel_dl}
<p class="caption"><strong>Methods.</strong> {note}</p>
"""


# --------------------------------------------------------------------------- #
# Top-1000 selection + HTML table + top1000.tsv
# --------------------------------------------------------------------------- #
def select_top(df, cols, n=1000):
    """Top-N off-targets by CFD desc, dropping on-/near-on-target rows.

    Filter mm+b > 1: the perfect matches (the on-target among them) and the 1-edit
    off-targets are left out of the top-N table, its TSV and the Section-2 plots
    (plot_scatter_panels), and the report says so under each (top_exclusion_note):
    they are all in the validation panel. (CRISPRme_plots.py, the results page's
    top-1000 plots, no longer filters them since 2.8.1.)

    The sort is stable: rows of one score keep the table's order. pandas' default
    (quicksort) is not: the order it gave tied rows depended on the whole column, so a
    row added anywhere could renumber them.
    """
    work = df.copy()
    if "mmb" in cols:
        work = work[_to_int_series(work[cols["mmb"]]) > 1]
    if "cfd" in cols:
        work = work.assign(
            _cfd=pd.to_numeric(work[cols["cfd"]], errors="coerce").fillna(-1.0)
        ).sort_values("_cfd", ascending=False, kind="stable").drop(columns=["_cfd"])
    return work.head(n)


def cb_axis_cols(df, cols):
    """``cols`` with every per-axis key repointed at the CRISPR-Bulge projection.

    The CRISPR-Bulge table is RANKED by the CRISPR-Bulge score, but was rendered with
    the CFD projection's columns: its coordinate, alignment, mismatches and bulges were
    the CFD aligner's, beside a score the CB aligner produced. The two place the same
    haplotype at a different start on about 6% of rows, so a reader ordering primers
    from that table was reading an alignment that is not the one the row was ranked on.

    Only keys whose CB-projection column is actually present are moved; annotations and
    anything else shared stay as they are. ``cfd`` is deliberately NOT moved: the
    integrator writes no CFD score on the CRISPR-Bulge projection, so that column stays
    the CFD alignment's and the table says so.

    ``start`` and ``strand`` are NOT moved either, and that is deliberate: they are the
    SITE's identity. The per-site modal is built once and shared by both tables (keyed
    on the CFD coordinate, as is the companion's ``Site_start``), so a CB-axis position
    here would show one coordinate in the row and another in the modal it opens --
    the very defect the modal heading was just fixed for. The caption says that the
    alignment may begin a base or two from the position shown.
    """
    out = dict(cols)
    present = set(df.columns)
    for key, cb_name in (
        ("aln_spacer", "Aligned_spacer+PAM"),
        ("aln_ref", "Aligned_protospacer+PAM_REF"),
        ("aln_alt", "Aligned_protospacer+PAM_ALT"),
        ("pam", "PAM"), ("mm", "Mismatches"), ("bulges", "Bulges"),
        ("mmb", "Mismatches+bulges"), ("origin", "REF/ALT_origin"),
        ("pam_creation", "PAM_creation"), ("var_genome", "Variant_info_genome"),
        ("maf", "Variant_MAF"), ("rsid", "Variant_rsID"),
        ("samples", "Variant_samples"),
    ):
        full = f"{cb_name}_{_CRISPR_BULGE_PROJ}"
        if full in present:
            out[key] = full
    return out


def select_top_crispr_bulge(df, cols, n=1000):
    """Top-N off-targets by CRISPR-Bulge desc (mm+b > 1), when CRISPR-Bulge is computed.

    Mirrors :func:`select_top` (same on-/near-on-target filter, same curated
    columns, same stable sort) but ranks by the CRISPR-Bulge score instead of CFD.
    Returns an EMPTY frame when CRISPR-Bulge is absent, so the caller renders the
    CRISPR-Bulge table only when it exists.
    """
    if "crispr_bulge" not in cols:
        return df.iloc[0:0]
    work = df.copy()
    # Exclude on the axis this table RENDERS, not the other one. The table shows the
    # CRISPR-Bulge alignment's mm+b, so filtering on the CFD alignment's let rows whose
    # CB alignment needs 0 or 1 edits through -- and they then displayed
    # "Mismatches+bulges 0" and "Perfect_match Yes" inside a table whose own note says
    # perfect matches and <=1-edit sites are excluded.
    _mmb_key = "crispr_bulge_mmb" if "crispr_bulge_mmb" in cols else "mmb"
    if _mmb_key in cols:
        work = work[_to_int_series(work[cols[_mmb_key]]) > 1]
    work = work.assign(
        _cr=pd.to_numeric(work[cols["crispr_bulge"]], errors="coerce").fillna(-1.0)
    ).sort_values("_cr", ascending=False, kind="stable").drop(columns=["_cr"])
    return work.head(n)


def top_exclusion_note(df, cols, view, panel_name=None, panel_section=4,
                       mmb_le_1_name=None):
    """Caption for a top-N view that leaves out the sites with 0 or 1 mismatches +
    bulges (select_top, select_top_crispr_bulge, plot_scatter_panels): how many this
    run has, and where they are. The validation panel holds every one of them (the
    perfect matches first, the 1-edit sites among its hard-includes), and the mm+b
    <= 1 tier file the 1-edit off-targets. ``view`` names what leaves them out
    ("these plots"); ``panel_name`` / ``mmb_le_1_name`` are the bundled files (None
    when not bundled). Empty when the run has no such site, as nothing is left out.
    """
    if "mmb" not in cols:
        return ""
    mmb = _to_int_series(df[cols["mmb"]])
    n_perfect, n_one = int((mmb == 0).sum()), int((mmb == 1).sum())
    if not (n_perfect or n_one):
        return ""
    found = []
    if n_perfect:
        found.append(f"{n_perfect:,} perfect match{'' if n_perfect == 1 else 'es'} "
                     "(0 mismatches and bulges)")
    if n_one:
        found.append(f"{n_one:,} off-target{'' if n_one == 1 else 's'} with 1 "
                     "mismatch or bulge")
    note = (f"Not in {view}: the sites with 0 or 1 mismatches + bulges, here "
            + " and ".join(found) + ".")
    where = []
    if panel_name:
        total = n_perfect + n_one
        where.append(
            (f"All {total:,} are" if total > 1 else "It is")
            + f" in the recommended validation panel (Section {panel_section}, "
            f"<code>{_esc(panel_name)}</code>)"
            + (f", the perfect match{'' if n_perfect == 1 else 'es'} first"
               if n_perfect and n_one else "")
        )
    if n_one and mmb_le_1_name:
        which = ("The one with 1 mismatch or bulge is" if n_one == 1
                 else f"The {n_one:,} with 1 mismatch or bulge are")
        if where:
            which = which[0].lower() + which[1:]
        where.append(
            f"{which}{' also' if panel_name else ''} in <code>{_esc(mmb_le_1_name)}</code>")
    if where:
        note += " " + "; ".join(where) + "."
    return f'<p class="caption">{note}</p>'


def _esc(value):
    if _is_na(value):
        return ""
    return html.escape(str(value))


# All bundled downloads live under this subfolder in the report ZIP, so the top
# level contains ONLY report.html -- it is then self-evident that the reader opens
# report.html. The in-HTML links point here; the zip stores files under it.
DATA_SUBDIR = "data"


def _dl_href(name):
    """href to a bundled download (which lives under ``data/``). The visible link
    TEXT stays the bare filename; only the href is prefixed."""
    return f"{DATA_SUBDIR}/{_esc(name)}"


def _linkify_bundled_filenames(html, names):
    """Make EVERY inline ``<code>FILE</code>`` mention of a bundled file clickable
    (a download link into ``data/``), so any reference to a download in the report
    prose -- not just the dedicated download buttons -- is itself a link. ``names``
    is the set of files actually bundled, so a mention is only linked when the file
    exists. No inline ``<code>`` filename is pre-linked (see ``vc_html``), so a plain
    substring replace is safe and idempotent; a filename that is a substring of
    another never collides because the whole ``<code>...</code>`` token must match."""
    for name in names:
        if not name or name == "report.html":
            continue
        token = f"<code>{_esc(name)}</code>"
        if token in html:
            html = html.replace(
                token, f'<a href="{_dl_href(name)}" download>{token}</a>'
            )
    return html


# MAF footnote (report v2.4): explains every blank / em-dash MAF cell in the table
# and the curated download files. The panel name is READ FROM THE RUN (meta
# datasets), never hardcoded, so it stays correct for any variant database(s). A
# reference-only search has no panel: every MAF is blank, and the note says why.
# ``untiered``: the datasets a search resolved without the dict-less tiers, whose
# SNP rows carry the AF of their classic per-sample dictionaries, not AC/AN, in either
# mode. An AF the index holds is the one CRISPRitz add-variants copied from the VCF's
# INFO/AF; add-variants up to CRISPRitz 2.9.1 looks for the AF key in the VCF's first
# record only and reads every record's AF at that place in INFO, so on an index it built a
# record that has it elsewhere gets none (METHODS section 8; CRISPRitz 2.10.0 finds it by
# its key): the note says "the index's", not "the VCF's".
def maf_footnote(datasets=None, reference_only=False, untiered=None, several=False):
    """``several``: the search searched two or more datasets (``datasets`` names them),
    each with its own panel."""
    if reference_only:
        return (
            "AF = ALTERNATE-allele frequency of the variant behind an off-target (not a "
            "minor-allele frequency: it can exceed 0.5). "
            "AF blank (&mdash;) = reference off-target (no variant). This search used "
            "no variant dataset, so every AF is blank."
        )
    ds = datasets or "the variant panel"
    return (
        ("AF = ALTERNATE-allele frequency over the panel of its dataset. " if several
         else "AF = combined-panel ALTERNATE-allele frequency. ") +
        "It is not a MINOR-allele frequency and can exceed 0.5. "
        "AF blank (&mdash;) = reference off-target (no variant), a SNP not in the "
        "frequency panel, or an indel whose <code>AF</code> the index's indel log gives "
        "as 0, or not at all; for SNP variant off-targets the frequency is AC/AN over the "
        + (f"genotyped panel &mdash; here that of the dataset the variant comes from, each of "
           f"{ds} searched with its own, not a single ancestry. " if several else
           f"genotyped panel &mdash; here the merged {ds} union panel (the combined global "
           "AF), not a single ancestry. ") +
        # as analisi_indels_NNN.py has done in every release: an indel row takes the AF of
        # the index's indel log (final_result[16] = indel_data[3]), in either mode and with
        # or without the tiers (the SNPs beside it take the registry's, else the
        # dictionary's). The log holds no AF for any indel of the sites-only mega (its VCF
        # has no INFO/AF), nor, on an index CRISPRitz 2.9.1 or earlier built, for one
        # whose record has AF elsewhere in INFO than the VCF's first record
        "An indel, which the SNP-only frequency registry does not hold, has the "
        "<code>AF</code> of the index's indel log, which CRISPRitz "
        "<code>add-variants</code> copied from the VCF's <code>INFO/AF</code>, as rounded "
        "there. "
        # as resultIntegrator and _min_maf have done since 2.4.0: an AF that is 0 or
        # missing is NA, which the row's minimum leaves out, and a smaller AF is printed as
        # it is (no floor; up to 2.3.3 the integrator wrote 1e-05 for an AF of 0)
        "A variant whose allele frequency is 0 or missing (e.g. an allele that no "
        "individual of the panel carries) has no frequency: it is left out of a row's "
        "AF, the lowest frequency of the row's variants, which is blank when none of "
        "them has one. No floor is applied: a frequency below "
        "1&times;10<sup>&minus;5</sup> is shown as it is."
    ) + (
        f" For {_untiered_named(untiered)}, a SNP's frequency is instead the <code>AF</code> "
        f"of {'its' if len(untiered) == 1 else 'their'} classic per-sample dictionaries, "
        "which <code>add-variants</code> also copied from "
        f"{'its VCF' if len(untiered) == 1 else 'their VCFs'}, as rounded there: a SNP whose "
        "<code>AF</code> they give as 0, or not at all, has no frequency, and its AF is "
        "blank." if untiered else ""
    )


# Columns shown in the per-site observed-haplotypes modal (in this order). Read from
# each haplotype row dict by NAME; the Aligned_protospacer+PAM cell is wrapped in
# <code>. These are the companion-row keys build_observed_haplotypes_companion emits.
_OH_MODAL_COLS = (
    # Phase is here because the inputs card points a reader at it: a per-haplotype cis
    # phase asserted in prose and shown nowhere is a claim with no evidence on screen.
    #
    # BOTH alignments, each next to its own score. With one alignment column the modal
    # printed the CRISPR-Bulge number beside the CFD alignment -- on a real run the two
    # differ on 41% of the rows carrying both scores -- and a reader arriving from the
    # CRISPR-Bulge table, whose row shows that axis's alignment, met a modal showing the
    # other one for the same haplotype.
    "Variant_info_genome",
    "Aligned_protospacer+PAM", "CFD",
    "Aligned_protospacer+PAM_CRISPR_Bulge", "CRISPR_Bulge",
    "Mismatches", "Bulges", "Bulge_type", "Phase", "rsIDs", "AF", "N_carriers",
    "Carriers",
)


def _oh_modal_cfd(hap):
    """Float CFD of a haplotype row dict for sorting; non-numeric/NA sorts last."""
    try:
        return float(hap.get("CFD"))
    except (TypeError, ValueError):
        return float("-inf")


def _oh_modal_html(mid, haps, download_name, omitted_note="", greedy=False,
                   row_start=None):
    """Build the hidden per-site observed-haplotypes modal HTML.

    ``mid`` is the stable modal element id (also the ``data-oh`` target of the link
    in the Observed cell), ``haps`` the list of that site's haplotype row dicts (the
    companion rows), ``download_name`` the bundled companion TSV filename. The modal
    lists EVERY observed haplotype at the site in a table (sorted by CFD desc) and
    carries a close button + a download link; the toggle JS lives in render_html.
    Returns "" when there are no haplotypes. ``greedy``: the site of a _greedy_union
    row, whose heading names them as the link does (_hap_label).

    When ``download_name`` is falsy (the full companion TSV was size-gated out of the
    slim bundle), the download button is omitted and ``omitted_note`` -- a short HTML
    fragment pointing at ``--report-full`` / the result directory -- is shown in its
    place. The per-site haplotype table itself is ALWAYS rendered in full, unchanged,
    whether or not the TSV is bundled.
    """
    if not haps:
        return ""
    ordered = sorted(haps, key=_oh_modal_cfd, reverse=True)
    first = ordered[0]
    chrom = str(first.get("Chromosome", "NA"))
    # the coordinate the READER clicked, not the cluster's leftmost member: these differ
    # whenever a site's alignments span the merge window (chr8:25178138 opened a modal
    # headed 25178136), and a heading that disagrees with its row reads as another site
    start = str(row_start if row_start is not None else first.get("Site_start", "NA"))
    strand = str(first.get("Strand", "NA"))
    th = "".join(
        f"<th>{_esc(c.replace('_', ' '))}</th>" for c in _OH_MODAL_COLS
    )
    trs = []
    for hap in ordered:
        tds = []
        for c in _OH_MODAL_COLS:
            val = _esc(str(hap.get(c, "NA")))
            if c.startswith("Aligned_protospacer+PAM"):
                # BOTH alignments monospaced: comparing them base by base is the
                # point of showing two, and proportional type defeats it.
                val = f"<code>{val}</code>"
            tds.append(f"<td>{val}</td>")
        trs.append("<tr>" + "".join(tds) + "</tr>")
    download_link = ""
    if download_name:
        download_link = (
            f'<a class="download" href="{_dl_href(download_name)}" download>'
            f"&#11015; Download all {_hap_label(2)} (TSV)</a>"
        )
    elif omitted_note:
        # The full companion TSV was size-gated out of the slim bundle; the per-site
        # table above is intact, so just point at where the full file lives.
        download_link = f'<p class="caption">{omitted_note}</p>'
    return (
        f'<div class="oh-modal" id="{_esc(mid)}" hidden>'
        f'<div class="oh-modal-box">'
        f'<button class="oh-close" aria-label="Close">&times;</button>'
        f'<div class="oh-modal-head">{_esc(chrom)}:{_esc(start)} ({_esc(strand)}) '
        f'&mdash; {len(ordered)} {_hap_label(len(ordered), head=True, greedy=greedy)}</div>'
        f'<div class="oh-modal-body"><table class="oh-table"><thead><tr>{th}</tr>'
        f'</thead><tbody>{"".join(trs)}</tbody></table></div>'
        f'{download_link}</div></div>'
    )


# The ONLY <script> in report.html: a self-contained modal toggle (no external
# resources, no network, no eval). Clicking a `a.oh-open` in the Observed cell shows
# the backdrop + the modal whose id matches the link's data-oh; close on the x, on a
# backdrop click, and on Escape.
_OH_MODAL_SCRIPT = """<script>
(function(){
  var backdrop=document.getElementById('oh-backdrop');
  function closeAll(){
    if(backdrop){backdrop.hidden=true;}
    var mods=document.querySelectorAll('.oh-modal');
    for(var i=0;i<mods.length;i++){mods[i].hidden=true;}
  }
  document.addEventListener('click',function(e){
    var open=e.target.closest ? e.target.closest('a.oh-open') : null;
    if(open){
      e.preventDefault();
      var id=open.getAttribute('data-oh');
      var modal=id?document.getElementById(id):null;
      if(modal){
        if(backdrop){backdrop.hidden=false;}
        modal.hidden=false;
      }
      return;
    }
    if(e.target.classList && e.target.classList.contains('oh-close')){closeAll();return;}
    if(e.target===backdrop){closeAll();return;}
  });
  document.addEventListener('keydown',function(e){
    if(e.key==='Escape'||e.key==='Esc'){closeAll();}
  });
})();
</script>"""


def build_observed_haplotypes_modals_html(oh_modals):
    """Assemble the backdrop + every per-site modal + the single toggle script.

    ``oh_modals`` is the site_id -> modal-HTML dict populated as a side effect of the
    top-1000 table renders (deduped across the CFD + CRISPR-Bulge tables). Returns ""
    when there are no modals, so a report with no multi-haplotype site adds nothing.
    """
    if not oh_modals:
        return ""
    return (
        '<div id="oh-backdrop" class="oh-backdrop" hidden></div>'
        + "".join(oh_modals.values())
        + _OH_MODAL_SCRIPT
    )



SCOPED_SCORES_NAME = "haplotype_scores_top1000.tsv"


def _staged_targets_for_scores(staging, top_df, cols, has_crispr_bulge, top_df_cb=None):
    """A curated top-1000 table for ``--targets``, written before the report's own.

    The staged ``top1000.tsv`` is written AFTER the HTML, and the scoped companion has
    to exist BEFORE it so the page cannot claim a file that was never made. Rather than
    reorder the report's own writes, this puts the same curated frame in a scratch file
    the scoped build reads and nothing else sees.

    BOTH TABLES. The observed-haplotypes companion covers the CRISPR-Bulge-ranked
    top-1000 as well as the CFD-ranked one, and the verdicts joined onto it come from
    the scorer run over THESE targets. Staging only the CFD frame left every site that
    is in the CRISPR-Bulge table alone reading ``not-in-scored-companion`` -- honest,
    but a verdict we could have had. The rows are concatenated and de-duplicated on
    the frame's own index, so a site in both tables is scored once.
    """
    try:
        path = os.path.join(staging, ".targets_for_scores.tsv")
        _frame = top_df
        if top_df_cb is not None and len(top_df_cb):
            try:
                import pandas as _pd
                _frame = _pd.concat([top_df, top_df_cb])
                _frame = _frame[~_frame.index.duplicated(keep="first")]
            except Exception:       # noqa: BLE001 - fall back to the CFD frame alone
                _frame = top_df
        write_top1000_tsv(_frame, cols, has_crispr_bulge, path)
        return path
    except Exception as exc:  # noqa: BLE001 - no targets -> no scoped companion
        # SAY WHY. Returning "" silently meant the scored columns were simply absent
        # from the companion with no trace anywhere -- the failure mode this whole
        # file is written against.
        sys.stderr.write("generate-report: could not stage the top-1000 for the "
                         "scored columns: %s\n" % exc)
        return ""

def _derive_verdict(row):
    """Decide ``above_threshold`` from the row's OWN CRISPR-Bulge score, when the
    scorer could not.

    Only ever fills a verdict that is absent or non-committal ("unknown...",
    "not-in-scored-companion", "not-scored"): a yes/no the scorer DID give is never
    overwritten, so the joined answer always wins where there is one.

    This is not a second implementation of the scorer. The threshold comes from
    ``cb_operating_point.sensitive_threshold()`` -- the single source the scorer reads
    too -- and applying ``>=`` to a number already printed on the row is the whole of
    the operating point. What it changes is PROVENANCE, which ``score_status`` records
    as ``derived-from-search-score`` so a reader can tell the two apart.

    Without it the flag UNDER-CALLS: on a real run 15 rows displayed a CRISPR-Bulge at
    or above the point while the flag said "unknown" or "not-in-scored-companion", and
    this release's own guidance is to trust the flag over the score.
    """
    verdict = str(row.get("above_threshold", "") or "").strip()
    if verdict in ("yes", "no"):
        return False
    raw = row.get("CRISPR_Bulge")
    try:
        score = float(str(raw).strip())
    except (TypeError, ValueError):
        return False
    if score < 0:                 # the -1.0 sentinel is "not scored", not a score
        return False
    try:
        import observed_haplotypes_companion as _ohc
        import cb_operating_point as _cbop
        thr = _cbop.sensitive_threshold()
    except Exception:             # noqa: BLE001 - no threshold -> leave the row alone
        return False
    row["above_threshold"] = "yes" if score >= thr else "no"
    row["score_status"] = _ohc.DERIVED_FROM_SEARCH_SCORE
    return True


def _enrich_with_scores(oh_rows, scores_path):
    """Carry the scorer's verdict, status and ranks onto the observed haplotypes.

    JOINED, NOT RECOMPUTED. ``above_threshold`` is an operating point on CRISPR-Bulge
    and ``score_status`` encodes a dozen reasons a number is absent; re-deriving either
    here would be a second implementation to drift from the first. The numbers keep
    coming from the tool that owns them.

    The scored companion's grain is site x haplotype x alignment BLOCK -- on a real
    report 575 haplotypes have three rows and one has nine -- so each haplotype's rows
    are collapsed to the one with the highest CRISPR-Bulge. That is the row the verdict
    turns on, since the threshold is a CRISPR-Bulge operating point, so the collapse
    cannot change an answer: a haplotype is above the point if its best CRISPR-Bulge is.

    Returns the number of rows enriched. Rows it cannot speak for keep their stated
    reason, written by the companion writer -- never a blank.
    """
    if not oh_rows or not scores_path or not os.path.isfile(scores_path):
        return 0
    import observed_haplotypes_companion as _ohc
    oh_writer_not_scored = _ohc.NOT_SCORED
    oh_writer_not_in_companion = _ohc.NOT_IN_SCORED_COMPANION

    def _canon(text):
        s = str(text or "").strip()
        if not s or s.upper() in ("NA", "-", "."):
            return ""
        return ",".join(sorted(p.strip() for p in s.split(",") if p.strip()))

    best = {}
    try:
        with open(scores_path, "r") as fh:
            hdr = None
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if hdr is None:
                    hdr = f
                    continue
                r = dict(zip(hdr, f))
                key = (r.get("chrom", ""), _canon(r.get("variant_set")))
                if not key[1]:
                    continue        # an empty variant set is not a key (see _vkey)
                try:
                    cb = float(r.get("crispr_bulge", ""))
                except (TypeError, ValueError):
                    cb = float("-inf")
                if key not in best or cb > best[key][0]:
                    best[key] = (cb, r)
    except (OSError, IOError):
        return 0

    n = 0
    for row in oh_rows:
        hit = best.get((str(row.get("Chromosome", "")),
                        _canon(row.get("Variant_info_genome"))))
        if not hit:
            # THE SCORED COMPANION EXISTS AND DOES NOT NAME THIS HAPLOTYPE. Say that,
            # rather than leaving the writer's "not-scored" -- which means "there is no
            # scored companion" and, on a row that DOES display a CRISPR-Bulge number
            # (22 of 905 on a real run; the number comes from the search's own table,
            # not the scorer's), reads as a status denying a score printed beside it.
            for _k in ("above_threshold", "score_status"):
                if not str(row.get(_k, "")).strip() or row.get(_k) == oh_writer_not_scored:
                    row[_k] = oh_writer_not_in_companion
            _derive_verdict(row)
            continue
        r = hit[1]
        for dst, src in (("above_threshold", "above_threshold"),
                         ("score_status", "score_status"),
                         ("rank_in_site_by_score", "rank_in_site_by_score"),
                         ("rank_score_axis", "rank_score_axis")):
            val = (r.get(src) or "").strip()
            if val:
                row[dst] = val
        # A JOINED VERDICT THAT CANNOT ANSWER THE QUESTION, beside a number that can.
        # "unknown" is the scorer's word for "the frame I harvested carries no
        # CRISPR-Bulge column" -- true of it, and nothing to do with whether THIS
        # haplotype is above the point. Where the row shows a CRISPR-Bulge score, the
        # point can be applied to it.
        _derive_verdict(row)
        n += 1
    return n

def _bundle_scoped_haplotype_scores(staging, result_dir, targets_path):
    """Write the per-haplotype companion restricted to the report's top-1000 sites.

    Returns its path, or "" when it could not be written -- which must never abort a
    report, exactly as the bundled TSVs beside it do not. A report without this file is
    the report we shipped before it existed; a report that failed to build because a
    supplementary companion raised would be a regression.

    Scoped on purpose. ``--targets`` takes the report's own curated top-N download, so
    the companion covers the sites the report SHOWS and stays small. The unscoped file
    for the same run is 627 MB against a 4.4 MB report, and is written to the result
    directory by the pipeline instead.
    """
    if not result_dir or not targets_path or not os.path.isfile(targets_path):
        return ""
    here = os.path.dirname(os.path.abspath(__file__))
    scripts = os.path.normpath(os.path.join(here, os.pardir, "scripts"))
    if scripts not in sys.path:
        sys.path.append(scripts)
    try:
        import haplotype_scores
    except ImportError as exc:  # noqa: BLE001 - a partial install, named not guessed
        sys.stderr.write("generate-report: %s unavailable (haplotype_scores not "
                         "importable: %s)\n" % (SCOPED_SCORES_NAME, exc))
        return ""
    out_path = os.path.join(staging, SCOPED_SCORES_NAME)
    try:
        haplotype_scores.build(result_dir, out_path, targets=targets_path,
                               log=lambda _m: None)
    except Exception as exc:  # noqa: BLE001 - supplementary: warn and carry on
        sys.stderr.write("generate-report: %s unavailable: %s\n"
                         % (SCOPED_SCORES_NAME, exc))
        try:
            os.remove(out_path)        # never bundle a partial file
        except OSError:
            pass
        return ""
    return out_path if os.path.isfile(out_path) else ""

def build_table_html(top_df, cols, has_crispr_bulge, datasets="", site_map=None,
                     oh_modals=None, oh_download_name=None, oh_omitted_note="",
                     reference_only=False, untiered=None, several=False, gate_prefix="_gate_cfd"):
    """Scrollable inline top-N table, sorted by CFD desc (opens offline).

    The ONLY interactivity is the per-site observed-haplotype modal: when ``site_map``
    is given and a row's SITE carries >=2 distinct observed haplotypes, the "Observed"
    cell gains an ``N other haplotypes`` link that opens a modal (whose HTML is
    accumulated in ``oh_modals`` and whose single toggle script lives in render_html).
    The modal always lists every haplotype at the site; ``oh_download_name`` adds a
    "Download all observed haplotypes (TSV)" button, and when it is None (the companion
    was size-gated out of the slim bundle) ``oh_omitted_note`` replaces that button.

    Renders EXACTLY the ONE curated column set (``CURATED_COLUMNS``) that every
    download file uses -- so the table and top1000.tsv / panel_top100.tsv / the
    per-tier TSVs all show the same columns, including the annotation columns
    (Gene, Gene_distance_kb, GENCODE, ENCODE, DHS) and CRISPR-Bulge when computed. Cells
    come from ``build_curated_frame`` (values resolved by name; missing -> "-").
    The aligned protospacer+PAM cell is wrapped in <code>; the MAF em-dash keeps
    its footnote (``reference_only`` gives the footnote of a search with no variant
    dataset; ``untiered``, the one of a search with datasets without the dict-less
    tiers; ``several``, of a search of two or more datasets, each with its own panel).
    Extra columns don't break the scroll box / sticky header.
    """
    curated = build_curated_frame(top_df, cols, has_crispr_bulge, start_rank=1,
                                  gate_prefix=gate_prefix)
    headers = list(curated.columns)
    head_html = "".join(f"<th>{_esc(h)}</th>" for h in headers)

    # build_curated_frame preserves top_df row order, so a positional reset-index view
    # lets us key each rendered row back to its raw site identity (chrom + highest-CFD
    # start) and, via site_map, reach the per-site observed-haplotype modal.
    raw = top_df.reset_index(drop=True)
    _raw_chrom = "Chromosome" in raw.columns
    _raw_start = "Start_coordinate_(highest_CFD)" in raw.columns

    # the three lines of the alignment (spacer, REF protospacer, ALT protospacer) are
    # monospaced so their columns line up with each other, cell under cell
    aligned_hdrs = ("Aligned_spacer+PAM", "Aligned_protospacer+PAM_REF",
                    "Aligned_protospacer+PAM")
    observed_hdr = "Observed"
    maf_hdr = "AF"
    maf_missing_seen = False
    body_rows = []
    for i, (_idx, row) in enumerate(curated.iterrows()):
        cells = []
        for h in headers:
            val = row[h]
            if h in aligned_hdrs:
                cells.append(f"<code>{_esc(val)}</code>")
            elif h == maf_hdr:
                if val == CURATED_MISSING:
                    maf_missing_seen = True
                    cells.append("&mdash;")
                else:
                    cells.append(_esc(val))
            elif h == observed_hdr:
                cell = _esc(val)
                # When this SITE carries >=2 distinct observed haplotypes, surface the
                # OTHER ones behind a link that opens a per-site modal (built once per
                # site, deduped across the CFD + CRISPR-Bulge tables via oh_modals).
                if site_map and _raw_chrom and _raw_start:
                    _key = (str(raw.at[i, "Chromosome"]),
                            str(raw.at[i, "Start_coordinate_(highest_CFD)"]))
                    haps = site_map.get(_key)
                    if haps and len(haps) >= 2:
                        n_other = len(haps) - 1
                        mid = "ohm-" + re.sub(r"[^0-9A-Za-z]+", "-",
                                              _key[0] + "-" + _key[1])
                        # a dense window's greedy alignment (_greedy_union): the site's
                        # other rows are its other greedy alignments, not observed
                        # haplotypes
                        greedy = _greedy_union(raw.iloc[i], cols)
                        cell += (
                            f' &middot; <a class="oh-open" href="#" data-oh="{mid}">'
                            f'{n_other} other {_hap_label(n_other, greedy=greedy)}</a>'
                        )
                        if oh_modals is not None and mid not in oh_modals:
                            oh_modals[mid] = _oh_modal_html(
                                mid, haps, oh_download_name, oh_omitted_note, greedy,
                                row_start=_key[1])
                cells.append(cell)
            else:
                cells.append(_esc(val))
        body_rows.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")

    footnote = ""
    if maf_missing_seen:
        footnote = (f'<p class="caption">'
                    f'{maf_footnote(datasets, reference_only, untiered, several)}</p>')

    table = (
        '<div class="ottable-wrap"><table class="ottable">'
        f"<thead><tr>{head_html}</tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody>"
        "</table></div>"
    )
    return table + footnote


def write_top1000_tsv(top_df, cols, has_crispr_bulge, path, gate_prefix="_gate_cfd"):
    """Write the top-N rows as a CURATED-column TSV (shared curated schema)."""
    write_curated_tsv(top_df, cols, has_crispr_bulge, path, start_rank=1,
                      gate_prefix=gate_prefix)


# --------------------------------------------------------------------------- #
# HTML assembly
# --------------------------------------------------------------------------- #
_CSS = """
:root { color-scheme: light; }
body { font-family: -apple-system, Segoe UI, Roboto, Helvetica, Arial, sans-serif;
       margin: 0; padding: 26px 14px; color: #1a202c; line-height: 1.45;
       background-color: #eef2f7; }
.page { max-width: 1180px; margin: 0 auto; background: #ffffff; padding: 26px 34px 34px;
        border-radius: 10px; box-shadow: 0 2px 16px rgba(20,40,80,0.14); }
.report-header { display: flex; align-items: center; gap: 18px;
                 border-bottom: 2px solid #edf2f7; padding-bottom: 14px;
                 margin-bottom: 1.2em; }
.report-header img.logo { height: 92px; width: auto; }
.report-header .titles { flex: 1 1 auto; }
.report-header h1 { margin: 0 0 0.05em; }
.legend { display: flex; flex-direction: column; gap: 10px; margin: 0.5em 0 1em; }
.legend-item { display: flex; gap: 16px; align-items: baseline; border: 1px solid #e6edf5;
               border-radius: 6px; padding: 10px 14px; background: #fbfcfe; }
.legend-term { flex: 0 0 215px; font-weight: 600; color: #2c5282; }
.legend-def { flex: 1 1 auto; color: #2d3748; font-size: 0.85em; }
.legend-def ul { margin: 0.4em 0 0; padding-left: 1.2em; }
.legend-def li { margin: 0.15em 0; }
.legend code { font-family: SFMono-Regular, Menlo, Consolas, monospace; font-size: 0.85em;
               background: #edf2f7; padding: 0 3px; border-radius: 3px; }
h1 { font-size: 1.5em; margin-bottom: 0.1em; }
h2 { font-size: 1.25em; margin-top: 1.8em; border-bottom: 1px solid #e2e8f0;
     padding-bottom: 0.2em; }
.subtitle { color: #4a5568; margin-top: 0; }
.caption { color: #718096; font-size: 0.85em; margin: 0.3em 0 1.2em; }
.summary-grid { display: flex; flex-wrap: wrap; gap: 24px; align-items: flex-start; }
.summary-card { flex: 0 1 auto; max-width: 460px; min-width: 0; }
.summary-card .caption { overflow-wrap: break-word; }
.matrix-card { flex: 1 1 460px; min-width: 420px; }
.matrix-title { font-weight: 600; margin-bottom: 0.4em; }
table.summary-table { border-collapse: collapse; margin: 0.2em 0; width: 100%;
                      max-width: 520px; }
table.summary-table td { border: 1px solid #e2e8f0; padding: 6px 10px;
                         vertical-align: top; }
table.summary-table td.k { background: #f7fafc; font-weight: 600; width: 250px; }
/* The standalone 'Analysis inputs & criteria' card is full page-width, so let its
   table fill the card (matching the caption below it) instead of the 520px cap used
   for the narrow flex-column summary-card table. */
.inputs-card table.summary-table { max-width: none; }
/* Matrix legend: a FULL-WIDTH band below the summary grid. The items flow across the
   page in responsive columns (filling the empty space under the matrix) instead of
   stacking in the narrow left column; the run-specific greyed note spans full width. */
.matrix-legend { margin: 14px 0 0; font-size: 0.85em; color: #475569; line-height: 1.5;
                 border-top: 1px solid #e2e8f0; padding-top: 10px; }
.matrix-legend .ml-title { font-weight: 600; color: #334155; margin-bottom: 6px; }
.matrix-legend .ml-items { column-width: 330px; column-gap: 32px; }
.matrix-legend .ml-item { break-inside: avoid; margin: 0 0 6px; }
.matrix-legend .ml-grey-note { margin-top: 6px; }
/* Observed-haplotypes per-site modal (opened from the Observed cell via one JS toggle). */
.oh-open{cursor:pointer;color:#2c5282;text-decoration:underline;white-space:nowrap}
.oh-backdrop{position:fixed;inset:0;background:rgba(20,30,50,.45);z-index:50}
.oh-modal{position:fixed;inset:0;z-index:51;display:flex;align-items:flex-start;justify-content:center;padding:4vh 12px;overflow:auto}
.oh-modal[hidden]{display:none}
.oh-backdrop[hidden]{display:none}
.oh-modal-box{background:#fff;border-radius:10px;max-width:1100px;width:100%;box-shadow:0 8px 40px rgba(20,40,80,.3);padding:16px 20px;position:relative}
.oh-close{position:absolute;top:8px;right:12px;border:none;background:none;font-size:1.5em;cursor:pointer;color:#4a5568}
.oh-modal-head{font-weight:600;color:#2c5282;margin:2px 28px 10px 0}
.oh-modal-body{overflow-x:auto}
table.oh-table{border-collapse:collapse;width:100%;font-size:0.8em}
table.oh-table th,table.oh-table td{border:1px solid #e2e8f0;padding:4px 8px;text-align:left;vertical-align:top}
table.oh-table th{background:#f7fafc}
.matrix-wrap { overflow-x: auto; }
table.matrix { border-collapse: collapse; font-size: 0.8em; }
table.matrix th, table.matrix td { border: 1px solid #e2e8f0; padding: 4px 9px;
                                   text-align: right; }
table.matrix th { background: #f7fafc; }
table.matrix td.grp { background: #edf2f7; font-weight: 600; text-align: center;
                      vertical-align: middle; }
table.matrix td.tot { font-weight: 600; background: #f7fafc; }
.grp-total { color: #718096; font-weight: 400; font-size: 0.85em; }
.plot { margin: 0.6em 0 0.6em; }
.plot img { max-width: 100%; height: auto; border: 1px solid #edf2f7; border-radius: 4px; }
a.download { display: inline-block; background: #2b6cb0; color: #fff;
             padding: 8px 16px; border-radius: 4px; text-decoration: none;
             margin: 4px 8px 4px 0; }
a.download:hover { background: #2c5282; }
.tier-downloads a.download { background: #4a5568; font-size: 0.85em;
                             padding: 6px 12px; }
.tier-downloads a.download:hover { background: #2d3748; }
.panel-grid { display: flex; flex-wrap: wrap; gap: 24px; }
table.thr-table { border-collapse: collapse; margin: 0.4em 0; }
table.thr-table th, table.thr-table td { border: 1px solid #e2e8f0; padding: 5px 12px; }
table.thr-table th { background: #f7fafc; text-align: left; }
table.thr-table td.num { text-align: right; font-variant-numeric: tabular-nums; }
a.tier-dl { color: #2b6cb0; text-decoration: none; font-size: 0.85em;
            font-variant-numeric: normal; }
a.tier-dl:hover { text-decoration: underline; }
tr.panel-hi td { background: #ebf8ff; }
.ottable-wrap { max-height: 560px; overflow: auto; border: 1px solid #ccc;
                border-radius: 4px; }
table.ottable { border-collapse: collapse; width: 100%; font-size: 0.8em; }
table.ottable th, table.ottable td { padding: 4px 8px; text-align: left;
                                     white-space: nowrap; }
table.ottable thead th { position: sticky; top: 0; background: #fff;
                         border-bottom: 2px solid #cbd5e0; z-index: 1; }
table.ottable tbody tr:nth-child(even) { background: #f6f6f6; }
table.ottable code { font-family: SFMono-Regular, Menlo, Consolas, monospace; }
footer { margin-top: 2.5em; color: #4a5568; font-size: 0.8em;
         border-top: 1px solid #e2e8f0; padding-top: 0.9em; }
footer .disclaimer { color: #742a2a; background: #fff5f5; border: 1px solid #fed7d7;
                     border-radius: 4px; padding: 10px 14px; margin-top: 0.8em; }
""".strip()

DISCLAIMER = (
    "This report is provided for research purposes only and on an \"AS IS\" basis, "
    "without warranty of any kind, express or implied, including without limitation "
    "any warranty of merchantability, fitness for a particular purpose, accuracy, "
    "completeness, or non-infringement. CRISPRme+ off-target predictions are "
    "computational and may contain false positives and false negatives; they are "
    "NOT a substitute for experimental validation and must not be the sole basis "
    "for any clinical, diagnostic, therapeutic, or regulatory decision. Results "
    "depend on the software version, algorithms, reference genome, PAM, search "
    "parameters, and variant datasets used, and MAY CHANGE as CRISPRme+, its methods, "
    "or the underlying data are updated or improved — a report reflects only the "
    "inputs and version stated above and is not a fixed or guaranteed output. To the "
    "maximum extent permitted by law, the authors, contributors, and their "
    "institutions make no warranties and accept no liability for any loss, injury, "
    "damage, cost, or claim, or for any decision, result, or clinical, diagnostic, "
    "therapeutic, regulatory, commercial, or other use of or reliance on this report "
    "or the software."
)


def _asset_data_uri(name):
    """Return a base64 data URI for a bundled asset (logo/background), or "".

    Resolves ``assets/<name>`` relative to the repo (this file lives in
    PostProcess/, assets/ is its sibling). Missing asset -> "" so the report
    degrades gracefully (no logo / plain background) instead of failing.
    """
    import base64
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in (os.path.join(here, "..", "assets", name),
                 os.path.join(here, "assets", name)):
        cand = os.path.abspath(cand)
        if os.path.isfile(cand):
            ext = name.rsplit(".", 1)[-1].lower()
            mime = {"svg": "image/svg+xml", "jpg": "image/jpeg",
                    "jpeg": "image/jpeg"}.get(ext, "image/" + ext)
            with open(cand, "rb") as fh:
                b64 = base64.b64encode(fh.read()).decode("ascii")
            return "data:%s;base64,%s" % (mime, b64)
    return ""


# What the legend's High_complexity_region entry says of the rows of a hyperdense window
# (build_annotation_legend_html), after _hvdr_how has said how the search reported a dense
# one: where a greedy worst-case alignment stands for a dense window -- a population-level
# report, and a --per-sample one before 2.10.0 (_GREEDY_DENSE) whose datasets all lack the
# dict-less tiers (_UNTIERED) -- one in a hyperdense window seldom exists in any one genome;
# in any other --per-sample report a dense window's rows are its carriers' own haplotypes, as
# any window's, and only a sites-only dataset's rows (the population-level analysis's, whose
# notes in the integrated results say so) are a greedy one.
_HYPERDENSE_ROWS = {
    False: ", so a worst-case alignment there seldom exists in any one genome.",
    True: ".",
}

# Annotation legend (Section 7): plain-language meaning of every annotation
# column value, so a reviewer never has to guess what "dELS" or "Tier1_TSG" is.
_ANNOTATION_LEGEND = [
    ("gene_name", "Gene", "Symbol of the nearest gene to the off-target site (from "
     "the supplied gene annotation); use with <code>Gene_distance_kb</code> to see "
     "whether a site falls in or near a gene of interest."),
    ("gene_dist", "Gene_distance_kb", "Signed distance in kilobases to the nearest "
     "gene: <code>0.0</code> means the site lies WITHIN a gene (the GENCODE column "
     "is then a genic feature, not <code>intergenic</code>); a non-zero value&rsquo;s "
     "magnitude is the distance to the nearest gene boundary and its sign indicates "
     "the side (upstream vs downstream of the gene)."),
    ("gene_region", "Gene_region", "The single, most functionally significant gene "
     "region of the off-target, for readability: <code>CDS</code> (protein-coding "
     "exon), <code>5'UTR</code> / <code>3'UTR</code>, <code>exon</code> "
     "(non-coding-transcript exon), <code>intron</code> (inside a gene body but not in "
     "an exon), or <code>intergenic</code> (outside protein-coding genes). "
     "<code>intergenic</code> is defined by <code>Gene_distance_kb &gt; 0</code> so it "
     "always agrees with the <code>Gene</code>/<code>Gene_distance_kb</code> columns; "
     "the sub-region is then read from the GENCODE feature-set (precedence "
     "CDS &gt; 5'UTR &gt; 3'UTR &gt; exon &gt; intron). The raw <code>GENCODE</code> "
     "column keeps the full overlapping feature-set."),
    ("gencode", "GENCODE", "Gene-model context of the site as labeled by the "
     "supplied GENCODE annotation: commonly <code>exon</code>, <code>CDS</code> "
     "(protein-coding sequence), <code>UTR</code>, <code>transcript</code>, "
     "<code>start_codon</code>/<code>stop_codon</code>, or <code>intergenic</code> "
     "(outside annotated genes); other feature terms (e.g. <code>protein_coding</code>, "
     "<code>intron</code>, <code>lincRNA</code>) may appear depending on the bundle."),
    ("dhs", "DHS", "DNase I Hypersensitive Site &mdash; a region of open, accessible "
     "chromatin (often regulatory), labeled by the tissue / organ system in "
     "which it is active (e.g. <code>Lymphoid</code>, <code>Neural</code>, "
     "<code>Tissue_invariant</code>)."),
    ("encode", "ENCODE / functional region", "Functional-region annotation "
     "(the built-in bundle uses ENCODE SCREEN v4 candidate <i>cis</i>-regulatory "
     "elements; a custom functional-region BED is reported in this column too). "
     "SCREEN v4 cCRE classes:<ul>"
     "<li><b>PLS</b> &mdash; promoter-like signature (at a transcription start "
     "site).</li>"
     "<li><b>pELS</b> &mdash; proximal enhancer-like signature (near a TSS, "
     "&le;2 kb).</li>"
     "<li><b>dELS</b> &mdash; distal enhancer-like signature (far from a TSS).</li>"
     "<li><b>CA-CTCF</b> &mdash; chromatin-accessible + CTCF binding (often "
     "insulator/architectural).</li>"
     "<li><b>CA-H3K4me3</b> &mdash; chromatin-accessible + H3K4me3, away from a "
     "TSS.</li>"
     "<li><b>CA-TF</b> &mdash; chromatin-accessible + transcription-factor "
     "binding.</li>"
     "<li><b>CA</b> &mdash; chromatin-accessible only.</li>"
     "<li><b>TF</b> &mdash; transcription-factor binding only (no high "
     "accessibility).</li></ul>"),
    ("cosmic", "COSMIC (Cancer Gene Census)", "The off-target lies in a gene catalogued in "
     "the COSMIC Cancer Gene Census &mdash; a curated list of genes causally "
     "implicated in cancer. Labels combine a confidence <b>tier</b> and the "
     "gene's documented <b>role(s)</b>:<ul>"
     "<li><b>Tier 1</b> &mdash; extensive, curated evidence of a direct, causal "
     "role in cancer.</li>"
     "<li><b>Tier 2</b> &mdash; strong but less-extensively-curated evidence.</li>"
     "<li><b>oncogene</b> &mdash; drives cancer when activated/over-active.</li>"
     "<li><b>TSG</b> &mdash; tumor-suppressor gene (drives cancer when "
     "lost/inactivated).</li>"
     "<li><b>fusion</b> &mdash; recurrently involved in cancer gene fusions.</li>"
     "</ul>A blank cell (&ndash;) means the site is not in a Cancer Gene Census "
     "gene. This flag is context for prioritization, not evidence of risk on its "
     "own."),
    ("intogen", "IntOGen (cancer driver genes)", "The off-target lies in a gene reported as a "
     "cancer <b>driver</b> by IntOGen (Integrative OncoGenomics) &mdash; a compendium of "
     "computationally-identified driver genes across tumour cohorts. IntOGen is released "
     "under a permissive <b>CC0</b> licence and is shown <b>by default</b>; it complements "
     "the curated COSMIC Cancer Gene Census (which is licence-gated and only shown if a "
     "licence is attested). A blank cell (&ndash;) means the site is not in an IntOGen "
     "driver gene. Like COSMIC, this flag is context for prioritization, not evidence of "
     "risk on its own."),
    ("complex_region", "High_complexity_region (variant-dense window)",
     "The <b>total number of variants in the protospacer window</b> around this "
     "off-target &mdash; a measure of <i>local variant density</i>, <b>not</b> the "
     "variant that creates this off-target. The row&rsquo;s <code>Variant</code> column "
     "names the specific variant(s) (as <code>chrom;pos;ref;alt</code>) that produce "
     "THIS off-target; this column (e.g. <code>16 in window</code>) counts ALL variants "
     "spanning the surrounding window, so a row can legitimately show one variant while "
     "its window count is much larger. {hvdr_how} A window is dense when it spells "
     "more sequences than <code>CRISPRME_IUPAC_CAP</code> allows (2<sup>"
     + str(wdens.DEFAULT_IUPAC_CAP) + "</sup> by default: each two-allele column doubles "
     "the count, a three-allele one triples it, a four-allele one quadruples it). One "
     "spelling 2<sup>" + str(wdens.HYPERDENSE_BITS) + "</sup> or more is hyperdense, and is "
     "flagged whatever that cap is, with the count (e.g. <code>24 in window (2^24.0 "
     "sequences)</code>): it matches nearly any guide somewhere{hyperdense_rows} "
     "<code>1 four-allele position</code>: the window "
     "holds a position where all four bases are observed alleles, which the variant genome "
     "writes <code>Q</code> (an <code>N</code> is an assembly gap and matches nothing)."),
]


# Scores & columns legend (Section 7, always shown): what every score/column in the
# tables means, with a primary citation AND a plain-language rule of thumb -- so a
# bench scientist can judge HOW risky a site is and a reviewer can trace provenance.
_SCORE_LEGEND = [
    # STATED ONCE, FOR BOTH SCORERS, and first: a reader who does not know this will
    # try to reproduce a score from the alignment printed beside it, fail on the rows
    # where the reference alignment is the higher one, and conclude the report is
    # wrong. (resultIntegrator.py writes both headline scores as max(ALT, REF); the
    # per-alignment values are kept in the _REF/_ALT columns.)
    ("Score shown (CFD, CRISPR-Bulge)",
     "Both headline scores are the <b>worst case of the two alignments at the "
     "site</b> &mdash; the higher of the REFERENCE sequence&rsquo;s score and the "
     "VARIANT sequence&rsquo;s &mdash; and not, in general, the score of the alignment "
     "printed beside them. This is deliberate and conservative: a site is reported at "
     "its most dangerous reading, so a variant that makes a site WORSE cannot be "
     "hidden by the reference alignment scoring low, and vice versa. The two "
     "alignments&rsquo; own scores are the <code>CFD_ref</code> / "
     "<code>CRISPR-Bulge_ref</code> columns here, and the "
     "<code>_REF</code>/<code>_ALT</code> pairs in the raw "
     "<code>integrated_results.tsv</code>. On a real genome-wide run the reference "
     "alignment is the higher one on <b>0.19% of rows</b> (340 of 182,158), so the two "
     "agree almost everywhere &mdash; but where they do not, re-scoring the displayed "
     "alignment will not reproduce the displayed number, and that is expected."),
    ("CFD",
     "<b>Cutting Frequency Determination</b> score (Doench <i>et al.</i>, "
     "<i>Nat. Biotechnol.</i> 2016) &mdash; a 0&ndash;1 estimate of how efficiently "
     "SpCas9 cuts a mismatched site relative to a perfect match (1 = as efficient as "
     "the on-target). Higher = more likely to be cut. <b>Rule of thumb:</b> on "
     "0-bulge (mismatch-only) sites treat CFD&nbsp;&ge;&nbsp;0.2 as worth validating; "
     "on single-bulge sites, where CFD is an extrapolation, rescue only HIGH CFD "
     "(&ge;&nbsp;0.5). This CFD rescue supplements the panel&rsquo;s primary "
     "CRISPR-Bulge sensitive selection (the 95%-recall operating point); on &ge;2-bulge sites CFD is an "
     "uncalibrated over-call and is not used to select (those sites are demoted). "
     "<b>Caveat:</b> CFD was trained on "
     "single-base mismatches; its values for sites containing DNA/RNA bulges "
     "(insertions/deletions) are an extrapolation beyond the model&rsquo;s training "
     "domain &mdash; for a 1-bulge site weigh CRISPR-Bulge there, and for a site needing "
     "&ge;2 bulges (where the ML score is also N/A) a high CFD is an uncalibrated "
     "over-call: such sites are kept in the recommended panel but demoted to the end "
     "(ranked after the calibrated hard-includes), so decide what to assay with that in mind."),
    ("CRISPR-Bulge",
     "CRISPR-Bulge score (Yaish &amp; Orenstein, <i>Nucleic Acids Res.</i> 2024) &mdash; an "
     "<b>independent</b> deep-learning (GRU-ensemble) 0&ndash;1 estimate of cleavage "
     "propensity, trained to handle DNA/RNA bulges &mdash; markedly more accurate than "
     "earlier models on bulge/gapped off-targets. Higher = more likely to be cut. Reported "
     "alongside CFD because the two models can disagree; <b>a site scored high by EITHER "
     "model warrants validation</b>. Its scale is model-relative (not directly comparable to "
     "CFD&rsquo;s), so its threshold tiers are its own. The model scores an alignment with at "
     "most one 1-bp bulge (its training data &mdash; ~4.6M measured off-targets &mdash; "
     "contains none with &ge;2 bulges); an off-target whose CRISPR-Bulge alignment needs "
     "&ge;2 bulges is OUT OF DOMAIN and reported as N/A (shown as <code>-</code> in these "
     "tables, recorded as <code>-1</code> in the raw <code>integrated_results.tsv</code>; "
     "never scored or ranked). <b>In the table ranked by CFD</b> the <code>Bulges</code> "
     "column beside it is the CFD alignment&rsquo;s, which can differ: a row may show 2 "
     "bulges there and still carry a CRISPR-Bulge score, because that score belongs to an "
     "alignment of the same site with one bulge or none. In the table ranked by "
     "CRISPR-Bulge every column is that row&rsquo;s own CRISPR-Bulge alignment, so its "
     "<code>Bulges</code> is the scored one and is never above 1. Judge out-of-domain rows "
     "by edit "
     "distance (mismatches+bulges) and manual review &mdash; CFD there is an uncalibrated "
     "extrapolation, not a validated score. Clean bulged sites (0 mismatches) are always "
     "hard-included in the validation panel so they are never dropped for lack of a score."),
    ("Mismatches",
     "Number of base substitutions between the guide and the genomic site (fewer = "
     "closer sequence match = generally higher off-target risk)."),
    ("Bulges",
     "DNA/RNA bulges (gaps) in the alignment &mdash; a bulge lets the guide pair with "
     "a genomic site of slightly different length (a small insertion/deletion)."),
    ("Mismatches+bulges",
     "Total edit distance (mismatches + bulges). The smallest values are the "
     "near-cognate sites that scoring models can under-weight, so the panel includes "
     "them regardless of score."),
    ("Perfect_match",
     "<b>Yes</b> when the site matches with <b>0 mismatches AND 0 bulges</b> &mdash; "
     "an exact genomic match, i.e. a candidate cut site indistinguishable from an "
     "intended on-target by sequence alone."),
    ("REF/ALT_origin",
     "Whether the site exists in the <b>reference</b> genome (<code>ref</code>) or is "
     "created/altered by a population <b>variant</b> (<code>alt</code>). Variant "
     "(alt) sites only exist in carriers of that variant."),
    ("PAM_creation",
     "Flagged when a variant creates a new PAM absent from the reference, enabling an "
     "off-target that reference-only tools miss."),
    ("Observed",
     "Whether this off-target is supported by <b>at least one real individual</b>: "
     "<code>reference</code> = present in the reference genome, so carried by "
     "essentially every individual; <code>N&nbsp;carriers</code> = a variant site "
     "carried by N named individuals in the panel (a genotyped index; under "
     "<code>--per-sample</code> these are the exact cis carriers); "
     "<code>observed</code> = a <b>single-variant</b> off-target whose variant has a "
     "non-zero allele frequency, so it is by definition carried by &ge;1 individual "
     "even on a sites-only panel that cannot name them; <code>putative</code> = a "
     "<b>multi-variant combination</b> whose cis co-occurrence cannot be confirmed "
     "(sites-only or unphased) &mdash; conservatively reported, may not exist in any "
     "single genome. Use it to prioritise genuine haplotypes for validation; "
     "<code>putative</code> multi-variant sites warrant the most scrutiny."),
    ("AF",
     "<b>Alternate</b>-allele frequency of the variant contributing to this off-target, "
     "over the genotyped panel (blank for reference sites) &mdash; not a MINOR-allele "
     "frequency, so it can exceed 0.5 where the alternate allele is the common one. "
     "<b>The minor-allele frequency is <code>1&nbsp;&minus;&nbsp;AF</code> wherever "
     "<code>AF&nbsp;&gt;&nbsp;0.5</code></b>; it is not reported as its own column "
     "because it equals AF on everything else &mdash; on a real genome-wide run only "
     "<b>1.1%</b> of the rows carrying a frequency (843 of 76,891) exceed 0.5. Where "
     "one does, the REFERENCE genome carries the MINOR allele, so the off-target is on "
     "most of the panel&rsquo;s chromosomes and a reference-only reading of the site "
     "understates it; at <code>AF&nbsp;=&nbsp;1</code> (9 rows of that run) no panel "
     "sample carries the reference allele at all. "
     "<b>When an off-target requires two or "
     "more co-occurring variants, the value shown is the MINIMUM allele frequency among "
     "them</b> &mdash; a conservative <b>upper bound</b> on how often the full haplotype "
     "(and therefore this off-target) can occur, because the haplotype can be no more "
     "frequent than its rarest variant, and may be much rarer&nbsp;&mdash;&nbsp;or "
     "absent&nbsp;&mdash;&nbsp;if the variants do not lie on the same haplotype. Under "
     "<code>--per-sample</code> the EXACT joint (cis) allele frequency is computed from "
     "the actual carriers instead. A variant whose allele frequency is 0 or missing has "
     "none and is left out of the minimum, and the value is blank when no variant of the "
     "off-target has one. No floor is applied: a frequency below "
     "1&times;10<sup>&minus;5</sup> is shown as it is."),
    ("Aligned protospacer+PAM notation",
     "In the aligned-sequence column: <b>UPPERCASE</b> = a base matching the guide, "
     "<b>lowercase</b> = a mismatch, and a dash <code>-</code> = a bulge/gap."),
]


def build_score_legend_html(untiered=None, gate=None):
    """Render the scores-&-columns legend (Section 7, always present). ``untiered``: the
    datasets a search resolved without the dict-less tiers, for which the Observed and MAF
    entries say what holds instead of their --per-sample claims: in a --per-sample report
    (_PER_SAMPLE) the Observed one as it holds when they are all of the search's datasets
    (_UNTIERED) or when they are not, in a population-level one what --per-sample gives
    there."""
    legend = list(_SCORE_LEGEND)
    if untiered:
        # what complete-search's banner says of them (and the Search mode row): a dense
        # window's greedy worst-case alignment lists the carriers of any of its variants
        # (and reads so when no dataset of the search has the tiers, _UNTIERED:
        # _greedy_union), and each variant has the AF that CRISPRitz add-variants copied from
        # the VCF into the classic dictionaries (an indel's, into the indel log), with no
        # joint AF
        named = _untiered_named(untiered)
        extra = {
            "Observed": "" if not _GREEDY_DENSE else (
                f" On {named}, a dense window flagged in <code>High_complexity_region</code> "
                "can be reported by its greedy worst-case alignment, which lists the carriers "
                "of any of its variants rather than its exact cis carriers: they need not carry "
                "every variant in it"
            ) + (
                ", so a row of two or more SNPs flagged there reads "
                "<code>N&nbsp;carriers (&gt;=1 of K vars, poss. chimera)</code>, as in a "
                "population-level search." if _UNTIERED else
                ". This search's other datasets have dict-less tiers, and the report cannot "
                "tell which dataset a row comes from, so a row of two or more SNPs flagged "
                "there still reads <code>N&nbsp;cis carriers</code>, and can be such an "
                "alignment.") if _PER_SAMPLE else (
                f" On {named}, <code>--per-sample</code> can still report a dense window by its "
                "greedy worst-case alignment, which lists the carriers of any of its variants "
                "rather than its exact cis carriers."),
            "AF": (
                f" For {named}, no joint allele frequency is computed"
                + ("" if _PER_SAMPLE else " under <code>--per-sample</code> either")
                + ", and each variant's frequency is the <code>AF</code> of "
                f"{'its' if len(untiered) == 1 else 'their'} classic per-sample dictionaries (an "
                "indel's, of the index's indel log), which CRISPRitz <code>add-variants</code> "
                f"copied from {'its VCF' if len(untiered) == 1 else 'their VCFs'}, as rounded "
                "there. One whose <code>AF</code> they give as 0, or not at all, is left out of "
                "the minimum, so the value shown can be that of a far more common variant (it is "
                "blank where none of them has a frequency)."),
        }
        legend = [(term, definition + extra.get(term, "")) for term, definition in legend]
    if gate and gate.get("used"):
        # the labels the carrier gate gives the rows it checked (render_gate_row)
        legend = [(term, definition + (
            " Where the carrier gate ran (Section 1), a row of two or more variants reads "
            "its tier: <code>together on N of H &lt;panel&gt; haplotypes</code> (A; "
            "<code>carried together by N &lt;panel&gt; samples, phase not known</code> when "
            "only unphased calls show it; <code>the same CFD on N of H &lt;panel&gt; "
            "haplotypes, which carry &lt;variants&gt;</code>, or <code>the same CFD as the "
            "reference here</code>, when a haplotype reaches the row's CFD without every "
            "variant, the others leaving it as it is), <code>not together on any of H "
            "&lt;panel&gt; haplotypes</code> (C1, with the number expected if the variants "
            "were independent; such a row is ranked after every other one, in its own "
            "table), <code>not checked: K of N variants not in &lt;panel&gt;</code> (C2, "
            "with the product of the variants' frequencies and the rarest, against the "
            "1e-06 / 0.001 bound: in a search of a sites-only dataset a C2 row below it is "
            "ranked after every other one too, in the same table, <code>not checked against "
            "phased haplotypes (no panel)</code> where no phased panel was read; elsewhere the "
            "bound is information only). A row of one variant reads its "
            "carriers, unless every haplotype carrying it has an indel that takes the "
            "target's bases off it (<code>all N &lt;panel&gt; haplotypes carrying it have "
            "an indel in the target</code>: C1, ranked after every other row as well). The "
            "carriers a population-level row lists are "
            "those of any of its variants; the panel's haplotypes are its individuals', not "
            "the patient's." if term == "Observed" else ""))
            for term, definition in legend]
    items = "".join(
        '<div class="legend-item"><div class="legend-term">%s</div>'
        '<div class="legend-def">%s</div></div>' % (term, definition)
        for term, definition in legend
    )
    return (
        '<p class="caption">What the score and key columns in the tables above (and '
        "in the downloads) mean, so a site can be judged not just by <i>where</i> it "
        "is but <i>how</i> likely it is to be cut.</p>"
        '<div class="legend">' + items + "</div>"
    )


def _hvdr_where(hvdr_bundle_name=None, hvdr_n_regions=0, report_full=False):
    """Where the full variant set of each high-variant-density window is, as the legend
    says it: in the per-chromosome beds of the result folder, and, for the windows near
    the top-ranked sites, in the report's ``hvdr_bundle_name`` (--report-full bundles them
    when there is such a window, ``hvdr_n_regions``)."""
    where = ("the full variant set for each window is in the "
             "<code>*high_variant_density_regions.bed</code> files of the result folder")
    if hvdr_bundle_name:
        return (f"{where}, and for the windows near the top-ranked sites in the bundled "
                f"<code>{_esc(hvdr_bundle_name)}</code>")
    if hvdr_n_regions and not report_full:
        return (f"{where}, which <code>--report-full</code>, or Include the full report on "
                "the web form, bundles for the windows near the top-ranked sites")
    return where


def _dense_greedy_clauses(df=None, cols=None, untiered=None):
    """Where a --per-sample search can still report a window denser than
    CRISPRME_IUPAC_CAP by its greedy worst-case alignment, each as a clause: on its datasets
    without the dict-less tiers, in a search before 2.10.0 (_GREEDY_DENSE), and at a flagged
    row that names no carrier, a sites-only dataset's (its rows are the population-level
    analysis's whatever the mode). Since 2.10.0 a genotyped dataset's dense window is the
    haplotypes its carriers have, as any window (new_simple_analysis.py). [] for a
    population-level search, which reports every window by its greedy worst case."""
    if not _PER_SAMPLE:
        return []
    clauses = []
    if untiered and _GREEDY_DENSE:
        clauses.append(f"on {_untiered_named(untiered)}, a window can still be reported by "
                       "its greedy worst-case alignment, whose listed carriers need not carry "
                       "every variant in it")
    if df is not None and cols and all(k in cols for k in ("complex_region", "origin", "samples")):
        flagged = df[~df[cols["complex_region"]].map(_is_na)]
        alt = flagged[cols["origin"]].astype(str).str.strip().str.lower().eq("alt")
        if bool((alt & flagged[cols["samples"]].map(lambda v: _count_samples(v) == 0)).any()):
            clauses.append("a flagged row that names no carrier, a sites-only dataset's, is its "
                           "window's greedy worst-case alignment, as in a population-level search")
    return clauses


def _hvdr_how(hvdr_where=None, clauses=None):
    """How the search reported a high-variant-density window, with where its variants are
    (_hvdr_where), as the legend says it: greedily in a population-level search, by the
    haplotypes its carriers have under --per-sample, with _dense_greedy_clauses's
    ``clauses`` (where it can still be greedy)."""
    where = hvdr_where or _hvdr_where()
    if not _PER_SAMPLE:
        return ("Such dense windows are reported greedily (one representative alignment is "
                f"shown; {where}).")
    return ("Under <code>--per-sample</code> such a window is reported, as any other, by the "
            f"haplotypes its carriers have ({where})" + "".join(f"; {c}" for c in clauses or [])
            + ".")


def build_annotation_legend_html(cols=None, df=None, hvdr_where=None, hvdr_how=None):
    """Render the annotation legend (Section 7). Only include an entry when its
    backing annotation column is actually present in this run (and, when ``df`` is
    given, carries at least one real value), so a run WITHOUT a given annotation is
    never falsely documented (e.g. a legacy/no-COSMIC or non-human/custom-genome
    run must not print a COSMIC Cancer Gene Census glossary). Returns "" when no
    entry qualifies, so the caller omits the whole section. ``cols=None`` keeps the
    legacy full legend (backward-compatible). ``hvdr_where`` (_hvdr_where's, which it
    defaults to) says where the variant set of a high-variant-density window is, and
    ``hvdr_how`` (_hvdr_how's, with it) how the search reported the window; what a
    hyperdense window's rows are follows the report's mode (_HYPERDENSE_ROWS)."""
    def _active(key):
        if cols is None:
            return True
        if key not in cols:
            return False
        if df is not None and cols[key] in df.columns:
            return bool(df[cols[key]].map(lambda v: not _is_na(v)).any())
        return True

    hyperdense_rows = _HYPERDENSE_ROWS[_PER_SAMPLE and not (_UNTIERED and _GREEDY_DENSE)]
    entries = [(t, d.replace("{hvdr_how}", hvdr_how or _hvdr_how(hvdr_where))
                .replace("{hyperdense_rows}", hyperdense_rows))
               for (k, t, d) in _ANNOTATION_LEGEND if _active(k)]
    if not entries:
        return ""
    items = "".join(
        '<div class="legend-item"><div class="legend-term">%s</div>'
        '<div class="legend-def">%s</div></div>' % (term, definition)
        for term, definition in entries
    )
    return (
        '<p class="caption">What the annotation columns in the table above (and '
        "in the downloads) mean. Annotations describe the genomic context of "
        "each off-target site; they help prioritize which sites to examine "
        "first.</p>"
        '<div class="legend">' + items + "</div>"
    )


def render_next_steps_box(vp, panel_filename=PANEL_TOP100_NAME, section_ref="Section&nbsp;4",
                           show_variant_step=True):
    """Plain-language 'What to do next' box -- turns the recommended panel into an
    actionable bench-validation workflow for a wet-lab reader.

    ``panel_filename``/``section_ref`` let a caller whose bundled panel file
    or section number differs from complete-search's own defaults (e.g.
    assembly-search's combined report) point at the right name/section
    without complete-search's own call site (which passes neither) changing
    behavior. ``show_variant_step`` drops the variant-created bullet when
    there's no VCF/variant panel in this run at all (assembly-search) --
    same reasoning as `render_validation_panel`'s `show_variant_row`."""
    panel_n = vp.get("panel_size", 0)
    n_perfect = int(vp.get("n_perfect", 0) or 0)
    max_pg = int(vp.get("max_perfect_per_guide", n_perfect) or 0)
    steps = []
    if max_pg >= 2:
        steps.append(
            "<b>Resolve the on-target first.</b> This guide has more than one perfect "
            "(0-mismatch / 0-bulge) match, so the intended on-target cannot be chosen "
            "from sequence alone &mdash; confirm it experimentally, or redesign the "
            "guide, before interpreting the rest."
        )
    steps.append(
        f"<b>Validate the recommended panel.</b> Design amplicon / rhAMP-Seq assays "
        f"for the ~{panel_n} sites in <code>{_esc(panel_filename)}</code> "
        f"({section_ref}) &mdash; the worst-case shortlist across all metrics."
    )
    steps.append(
        f"<b>Prioritize within the panel</b> sites that are (i) high CFD or {scorer_label()}, "
        "(ii) low edit-distance (few mismatches/bulges), and (iii) inside a gene "
        "&mdash; especially a COSMIC cancer gene."
    )
    if show_variant_step:
        steps.append(
            "<b>Read variant-created sites in context.</b> A site flagged "
            "<code>alt</code> only exists in carriers of that variant; its relevance "
            "depends on the allele frequency in your target population."
        )
    items = "".join(f'<li style="margin:0.35em 0">{s}</li>' for s in steps)
    return (
        '<div style="border:1px solid #9ae6b4;background:#f0fff4;border-radius:10px;'
        'padding:14px 18px;margin:1.2em 0">'
        '<div class="matrix-title">What to do next</div>'
        f'<ol style="margin:0.4em 0 0;padding-left:1.3em">{items}</ol></div>'
    )


def render_perfect_match_banner(vp):
    """Prominent banner for perfect (0 mismatch + 0 bulge) matches.

    A guide with several perfect genomic matches has no a-priori on-target -- each
    is an equally-efficient candidate cut site, and a perfect-match OFF-target is
    the highest-risk class. The red "no unambiguous on-target" warning fires only
    when a SINGLE guide has ``>= 2`` perfect matches (``max_perfect_per_guide``);
    a multi-guide run with exactly one perfect match per guide is NORMAL and gets
    the amber "presumed on-target(s)" note. ``0`` perfect matches -> empty string.
    """
    n = int(vp.get("n_perfect", 0) or 0)
    sites = vp.get("perfect_sites", []) or []
    # per-guide multiplicity drives ambiguity; default to n for legacy vp dicts
    max_pg = int(vp.get("max_perfect_per_guide", n) or 0)
    n_guides = int(vp.get("n_guides_with_perfect", 1) or 1)
    if n <= 0:
        return ""

    multi_guide = n_guides > 1

    def _origin_tag(s):
        # distinguish a UNIVERSAL reference match from a RARE variant-created one, so
        # a rare-allele perfect match is not presented as co-equal to the on-target.
        o = str(s.get("origin", "")).lower()
        m = s.get("maf")
        if o == "alt":
            if m is not None and m > 0:
                return f" <em>[variant-created, AF&nbsp;{m:.2g} &mdash; only in carriers]</em>"
            return " <em>[variant-created &mdash; only in carriers]</em>"
        if o == "ref":
            return " <em>[reference &mdash; present in all genomes]</em>"
        return ""

    def _fmt(s):
        strand = f" ({_esc(str(s.get('strand', '')))})" if s.get("strand") else ""
        loc = f"{_esc(str(s.get('chrom', '?')))}:{_esc(str(s.get('pos', '?')))}{strand}"
        # label the guide when several guides contribute perfect matches
        if multi_guide and s.get("guide"):
            loc = f"{_esc(str(s.get('guide')))} &rarr; {loc}"
        return loc + _origin_tag(s)

    site_list = ", ".join(_fmt(s) for s in sites[:20])
    if len(sites) > 20:
        site_list += ", &hellip;"

    if max_pg >= 2:
        lead = (
            "One or more guides match" if multi_guide else "This guide matches"
        )
        return (
            '<div style="border:2px solid #dc2626;background:#fef2f2;'
            'padding:0.9em 1.1em;margin:1em 0;border-radius:6px">'
            '<p style="margin:0 0 0.4em;color:#991b1b;font-size:1.1em">'
            "<strong>&#9888; Multiple perfect matches &mdash; no unambiguous "
            "on-target.</strong></p>"
            f'<p style="margin:0">{lead} <strong>multiple</strong> genomic '
            "sites with <strong>0 mismatches and 0 bulges</strong>. The intended "
            "on-target cannot be determined from sequence alone &mdash; "
            "<strong>every one is a candidate cut site</strong> (a perfect-match "
            "off-target cuts as efficiently as the on-target). All are placed at "
            "the top of the validation panel (Section&nbsp;4) and flagged "
            "<code>Perfect_match&nbsp;=&nbsp;Yes</code> in <code>panel_top100.tsv</code> (the "
            "top-1000 tables below exclude perfect matches, so the column is blank there). "
            f"Sites: {site_list}.</p></div>"
        )
    # each guide has exactly one perfect match (one guide, or one-per-guide)
    if n == 1:
        lead_txt = (
            "one genomic site matches with 0 mismatches / 0 bulges "
            f"({site_list}) &mdash; the presumed on-target"
        )
    else:
        lead_txt = (
            f"{n} genomic sites match with 0 mismatches / 0 bulges, one per guide "
            f"({site_list}) &mdash; the presumed on-target of each guide"
        )
    return (
        '<div style="border-left:4px solid #d97706;background:#fffbeb;'
        'padding:0.6em 0.9em;margin:1em 0">'
        f"<p style=\"margin:0\"><strong>Perfect match:</strong> {lead_txt}, "
        "included in the validation panel and flagged "
        "<code>Perfect_match&nbsp;=&nbsp;Yes</code>.</p></div>"
    )


def render_html(
    job_id, summary_matrix_html, scatter_panels, pop_uri, validation_html,
    table_html, tsv_gz_name, top1000_name, footer_html,
    panel_top100_name=None, tier_downloads=None,
    hvdr_bundle_name=None, hvdr_n_regions=0, perfect_banner="",
    cooc_bundle_name=None, cooc_n_rows=0, cooc_n_cis=0,
    snp_snp_bundle_name=None, snp_snp_n_rows=0, snp_snp_n_confirmed=0,
    indel_af_bundle_name=None, indel_af_n_rows=0,
    observed_haplotypes_bundle_name=None, observed_haplotypes_modals="",
    table_crispr_bulge_html="", inputs_criteria_html="", legend_html=None,
    next_steps_html="", plots_exclusion_note="", table_exclusion_note="", untiered=None,
    n_variant=None, unobserved_html="", unobserved_name=None, gate_companion_name=None,
    dense_greedy=None,
):
    # ``plots_exclusion_note`` / ``table_exclusion_note``: the top_exclusion_note
    # captions of Section 2 and Section 6 (empty when nothing is left out).
    # ``untiered``: the datasets a search resolved without the dict-less tiers, whose
    # dense windows the Section-6 caption qualifies (or what --per-sample gives there).
    # ``n_variant``: the number of variant-created off-targets (build_validation_panel).
    # ``unobserved_html``: the table of the rows the carrier gate ranks after every other
    # one (render_unobserved_section); ``unobserved_name`` / ``gate_companion_name`` their
    # curated download and the gate's own table (--report-full), when bundled.
    # ``dense_greedy`` (_dense_greedy_clauses): where a --per-sample search can still report
    # a dense window by its greedy worst-case alignment.
    gate_download = ""
    if unobserved_name:
        gate_download += (
            f'\n  <a class="download" href="{_dl_href(unobserved_name)}" download>'
            f"Ranked after the others: no panel haplotype carries them (curated TSV)</a>")
    if gate_companion_name:
        gate_download += (
            f'\n  <a class="download" href="{_dl_href(gate_companion_name)}" download>'
            f"Carrier gate, every alignment's tier (TSV gzip)</a>")
    scatter_html = []
    for title, caption, uri in scatter_panels:
        scatter_html.append(
            f'<h3 style="margin:0.8em 0 0.2em">{_esc(title)}</h3>'
            f'<div class="plot"><img alt="{_esc(title)}" src="{uri}"></div>'
            f'<p class="caption">{caption}</p>'
        )
    scatter_block = "\n".join(scatter_html)

    # The complete raw integrated_results dump is bundled only with --report-full,
    # in which case tsv_gz_name is its filename; otherwise it is None and we omit
    # the download link + its caption phrase (no broken link in the slim report).
    raw_download = ""
    raw_caption = ""
    if tsv_gz_name:
        raw_download = (
            f'\n  <a class="download" href="{_dl_href(tsv_gz_name)}" download>'
            f"Complete raw integrated results (all columns, TSV gzip)</a>"
        )
        raw_caption = (
            f" The complete integrated results (all columns) stays as the raw "
            f"<code>{_esc(tsv_gz_name)}</code>."
        )

    panel_download = ""
    panel_caption = ""
    if panel_top100_name:
        panel_download = (
            f'\n  <a class="download" href="{_dl_href(panel_top100_name)}" download>'
            f"Recommended hybrid panel (TSV)</a>"
        )
        panel_caption = (
            f" The recommended hybrid worst-case top-100 panel is also bundled as "
            f"<code>{_esc(panel_top100_name)}</code>."
        )

    # highly-complex (high-variant-density) regions: download link + a prominent
    # callout so a report reader is fully aware these windows exist and where to look.
    hvdr_download = ""
    hvdr_callout = ""
    if hvdr_bundle_name:
        hvdr_download = (
            f'\n  <a class="download" href="{_dl_href(hvdr_bundle_name)}" download>'
            f"Highly complex regions near top sites ({hvdr_n_regions:,}) &mdash; BED</a>"
        )
        # how the search reported them: greedily in a population-level search, by the
        # haplotypes their carriers have under --per-sample, but where _dense_greedy_clauses
        # say (``dense_greedy``)
        how = (
            "carry so many overlapping variants that a single greedy worst-case alignment "
            "is reported for each (flagged in the <code>High_complexity_region</code> "
            "column of the table) &mdash; ADDITIONAL haplotype alignments may exist there. "
            if not _PER_SAMPLE else
            "carry so many overlapping variants that they are flagged in the "
            "<code>High_complexity_region</code> column of the table; under "
            "<code>--per-sample</code> each is reported, as any other window, by the "
            "haplotypes its carriers have" + "".join(f"; {c}" for c in dense_greedy or [])
            + ". ")
        hvdr_callout = (
            f'<p class="caption" style="border-left:4px solid #d97706;'
            f'padding-left:0.7em;background:#fffbeb">'
            f"<strong>Highly complex (high-variant-density) regions:</strong> "
            f"{hvdr_n_regions:,} window(s) overlapping the top-ranked reported off-targets "
            f"{how}"
            f"Those regions (span, variant count, carriers, full IUPAC protospacer) are "
            f"bundled as <code>{_esc(hvdr_bundle_name)}</code>. The <strong>complete "
            f"genome-wide</strong> flag is in the <code>High_variant_density_region</code> "
            f"column of the integrated results (every site).</p>"
        )

    # SNP+indel cis co-occurrence companion: download link + a callout naming the
    # CONFIRMED-cis site count (a phased indel + nearby SNP on the same haplotype).
    cooc_download = ""
    cooc_callout = ""
    if cooc_bundle_name:
        cooc_download = (
            f'\n  <a class="download" href="{_dl_href(cooc_bundle_name)}" download>'
            f"SNP + indel cis co-occurrences ({cooc_n_cis:,} confirmed-cis) &mdash; TSV</a>"
        )
        cooc_callout = (
            f'<p class="caption" style="border-left:4px solid #2563eb;'
            f'padding-left:0.7em;background:#eff6ff">'
            f"<strong>SNP + indel cis co-occurrences:</strong> "
            f"{cooc_n_cis:,} confirmed-cis site(s) (of {cooc_n_rows:,} candidate "
            f"co-occurrences) where an indel and a nearby SNP fall on the <em>same "
            f"haplotype</em> (phased), so both edits are carried together by the same "
            f"individuals &mdash; a joint off-target that neither variant produces "
            f"alone. Each row lists the indel, the cis SNP (rsID), the phase, the "
            f"joint allele frequency, and the carrier sample(s); the full list is "
            f"bundled as <code>{_esc(cooc_bundle_name)}</code>.</p>"
        )

    # SNP+SNP co-occurrence companion: download link + callout (mirrors the SNP+indel
    # block; CONFIRMED = phased same-haplotype on a genotyped panel, PUTATIVE = sites-
    # only / unphased with a conservative min-AF joint bound).
    snp_snp_download = ""
    snp_snp_callout = ""
    if snp_snp_bundle_name:
        snp_snp_download = (
            f'\n  <a class="download" href="{_dl_href(snp_snp_bundle_name)}" download>'
            f"SNP + SNP co-occurrences ({snp_snp_n_confirmed:,} confirmed) &mdash; TSV</a>"
        )
        snp_snp_callout = (
            f'<p class="caption" style="border-left:4px solid #7c3aed;'
            f'padding-left:0.7em;background:#f5f3ff">'
            f"<strong>SNP + SNP co-occurrences:</strong> "
            f"{snp_snp_n_confirmed:,} confirmed same-haplotype site(s) (of "
            f"{snp_snp_n_rows:,} co-occurrence row(s)) where an off-target requires "
            f"&ge;2 nearby SNP alt alleles together &mdash; a joint off-target that no "
            f"single SNP produces alone. CONFIRMED = phased cis on a genotyped panel; "
            f"PUTATIVE = sites-only / unphased, reported with a conservative min-AF "
            f"upper bound on the joint frequency. Bundled as "
            f"<code>{_esc(snp_snp_bundle_name)}</code>.</p>"
        )

    # per-dataset INDEL allele frequency companion (mega sites-only panel): download
    # link + a short callout. The SNP-only registry cannot carry indel AF, so this
    # sidecar is the source of per-dataset AF_<label> + AF_max for indel off-targets.
    indel_af_download = ""
    indel_af_callout = ""
    if indel_af_bundle_name:
        indel_af_download = (
            f'\n  <a class="download" href="{_dl_href(indel_af_bundle_name)}" download>'
            f"Indel per-dataset allele frequencies ({indel_af_n_rows:,}) &mdash; TSV</a>"
        )
        indel_af_callout = (
            f'<p class="caption" style="border-left:4px solid #0891b2;'
            f'padding-left:0.7em;background:#ecfeff">'
            f"<strong>Indel per-dataset allele frequencies:</strong> "
            f"{indel_af_n_rows:,} indel off-target row(s) annotated with each source "
            f"panel's allele frequency (<code>AF_&lt;dataset&gt;</code>) and the "
            f"cross-panel maximum (<code>AF_max</code>). The SNP-only Tier-0 registry "
            f"cannot hold indels, so an indel off-target's per-dataset AF comes from "
            f"this sidecar; bundled as <code>{_esc(indel_af_bundle_name)}</code>.</p>"
        )

    # observed-haplotypes companion: download link + callout. The per-cluster
    # representative in integrated_results keeps only the highest-scoring haplotype
    # per axis; this lists EVERY distinct observed variant haplotype of every site the
    # report shows -- the >=2 gate was dropped in 2.10.2 -- with both scores, carriers,
    # AF, phase, and the scorer's verdict joined in by _enrich_with_scores.
    observed_haplotypes_download = ""
    observed_haplotypes_callout = ""
    if observed_haplotypes_bundle_name:
        observed_haplotypes_download = (
            f'\n  <a class="download" href="{_dl_href(observed_haplotypes_bundle_name)}" '
            f'download>Observed haplotypes &mdash; every one, TSV</a>'
        )
        observed_haplotypes_callout = (
            f'<p class="caption" style="border-left:4px solid #059669;'
            f'padding-left:0.7em;background:#ecfdf5">'
            f"<strong>Every observed haplotype of these sites:</strong> "
            f"each off-target site is reported in the table above by a single "
            f"per-cluster representative (the highest-scoring haplotype on each "
            f"score axis). This sidecar lists <strong>every</strong> observed variant "
            f"haplotype of those sites &mdash; separate genotype combinations, each a "
            f"distinct experimental liability, including a site that has only one &mdash; "
            f"with BOTH the CFD and {scorer_label()} score, the variant set, rsIDs, "
            f"carriers, allele frequency, and each haplotype&rsquo;s "
            f"<strong>phase</strong> (<code>CONFIRMED</code> seen in cis on one real "
            f"phased haplotype, <code>PUTATIVE</code> not resolvable). Bundled as "
            f"<code>{_esc(observed_haplotypes_bundle_name)}</code>. "
            # WHAT IT IS NOT. The gate that used to live here is gone, so the honest
            # limit is now the only one: this is scoped to the sites the report SHOWS.
            # A reader treating it as the list of every variant off-target in the run
            # would still be reading a subset -- of sites, no longer of haplotypes --
            # so the whole-run file is named below.
            f"Each row also carries the scorer's verdict &mdash; "
            f"<code>above_threshold</code>, a never-blank <code>score_status</code> "
            f"and the haplotype's rank within its own site &mdash; so the risk and the "
            f"people who carry it are in one place. It covers the sites this report "
            f"shows; for the whole run, see the per-haplotype companion written beside "
            f"the results. "
            # THE OTHER HALF, NAMED. A reader who has only ever seen this companion
            # has no way to learn the broad view exists. Since 2.10.2 the scoped copy
            # is no longer shipped as a second file -- its columns are folded into this
            # one -- so this sentence is the ONLY pointer to the whole run's version,
            # which stays beside the results because it is 627 MB against a 4.4 MB
            # report.
            f"</p>"
        )
    # Prominent download + explainer shown right by the top-1000 table, where the
    # per-site "N other haplotypes" links live, so the full set is always one click
    # away from the table itself (the modal also carries this same link).
    observed_haplotypes_table_note = ""
    if observed_haplotypes_bundle_name:
        if _PER_SAMPLE:
            _oh_expl = (
                "Each row is the per-site representative (highest-scoring observed "
                "haplotype). Sites reached by &ge;2 distinct observed haplotypes show a "
                "<strong>&ldquo;N other observed haplotypes&rdquo;</strong> link in the "
                "<code>Observed</code> column &mdash; click it to see every haplotype a "
                "real individual carries at that site."
            ) + (
                f" On {_untiered_named(untiered)}, a site flagged in "
                "<code>High_complexity_region</code> can be reported by its dense window's "
                "greedy worst-case alignments instead, whose listed carriers need not carry "
                "every variant in them" + (
                    ": a row of two or more SNPs there reads "
                    "<strong>&ldquo;N carriers (&gt;=1 of K vars, poss. chimera)&rdquo;</strong>, "
                    "and its link <strong>&ldquo;N other variant combinations&rdquo;</strong>, "
                    "as in a population-level search." if _UNTIERED else
                    # (a search that also has a dataset with the tiers)
                    ". This search's other datasets have dict-less tiers, and the report "
                    "cannot tell which dataset a row comes from, so a row of two or more SNPs "
                    "there still reads <strong>&ldquo;N cis carriers&rdquo;</strong>, and its "
                    "link <strong>&ldquo;N other observed haplotypes&rdquo;</strong>, and can be "
                    "such an alignment.") if untiered and _GREEDY_DENSE else ""
            )
        else:
            _oh_expl = (
                "Each row is the per-site representative (highest-scoring variant "
                "combination). Sites reached by &ge;2 distinct variant combinations show a "
                "<strong>&ldquo;N other variant combinations&rdquo;</strong> link in the "
                "<code>Observed</code> column &mdash; click it to see every worst-case "
                "combination enumerated at that site. These are reconstructed from the "
                "observed variants and are <strong>unphased</strong> (not confirmed on any "
                "one individual&rsquo;s haplotype); re-run the search per-sample "
                "(<code>--per-sample</code>, or Per-sample as the analysis on the web form) "
                "to resolve the true cis haplotypes and carriers."
            ) + (
                f" On {_untiered_named(untiered)}, <code>--per-sample</code> can still report "
                "a dense window by its greedy worst-case alignments, whose listed carriers need "
                "not carry every variant in them." if untiered and _GREEDY_DENSE else ""
            )
        observed_haplotypes_table_note = (
            f'<p class="caption">{_oh_expl}</p>'
            f'<p><a class="download" href="{_dl_href(observed_haplotypes_bundle_name)}" '
            f'download>&#11015; Download all {_hap_label(2)} (TSV)</a></p>'
        )

    # the CRISPR-Bulge-ranked top-1000 sits next to the CFD top-1000 in the Section-5 row
    # (two scorers -> two top-1000 downloads together), not buried in the per-tier list below.
    top1000_cb_download = ""
    if table_crispr_bulge_html:
        top1000_cb_download = (
            f'\n  <a class="download" href="{_dl_href("top1000_crispr_bulge.tsv")}" download>'
            f'Top-1000 by {scorer_label()} (curated TSV)</a>'
        )
    # per-tier curated downloads (Section 5). ``tier_downloads`` is a list of
    # (label, filename) for every non-empty threshold tier that was bundled.
    tier_download_html = ""
    tier_caption = ""
    if tier_downloads:
        links = "".join(
            f'\n  <a class="download" href="{_dl_href(fname)}" download>'
            f"{_esc(label)}</a>"
            for label, fname in tier_downloads
        )
        tier_download_html = (
            f'\n<p class="tier-downloads">{links}\n</p>'
        )
        # the variant-created subset is bundled only under --report-full (tsv_gz_name, the
        # raw dump's, is set then), and only when the search has such a site
        vc_bundled = any(fname.startswith("variant_created.") for _label, fname in tier_downloads)
        tier_caption = (
            " Per-threshold subsets (CFD and mismatch+bulge tiers"
            + (", plus the variant-created subset" if vc_bundled else "")
            + ") are bundled as curated-column TSVs so the panel can be expanded to any "
            "tier for review."
            + (" <code>--report-full</code>, or Include the full report on the web form, "
               "adds the variant-created subset."
               if n_variant and not vc_bundled and not tsv_gz_name else "")
        )

    logo_uri = _asset_data_uri("crisprme-logo.svg") or _asset_data_uri("crisprme-logo.png")
    # High-resolution seamless tile (1254px, ~0.85 MB JPEG) shown at 640px via
    # background-size, so the pattern keeps its density but stays crisp on
    # high-DPI/retina screens (the old 640px PNG was upscaled ~2x and looked soft).
    # Fall back to the full web-UI PNG tile if the report JPEG isn't bundled.
    bg_uri = (_asset_data_uri("crisprme_bg_report.jpg")
              or _asset_data_uri("crisprme_bg_tile.png"))
    logo_html = (f'<img class="logo" src="{logo_uri}" alt="CRISPRme+ logo">'
                 if logo_uri else "")
    bg_style = (f"<style>body {{ background-image: url('{bg_uri}');"
                f" background-repeat: repeat; background-size: 640px 640px; }}</style>"
                if bg_uri else "")
    if legend_html is None:
        legend_html = build_score_legend_html()
    # Section 7 always present (the scores/columns legend is always relevant)
    legend_section = (
        f"\n<h2>7. Legend &mdash; scores, columns &amp; annotations</h2>\n{legend_html}"
        if legend_html else ""
    )
    crispr_bulge_block = ""
    if table_crispr_bulge_html:
        crispr_bulge_block = (
            f'<h3 style="margin:1.4em 0 0.3em 0">Ranked by {scorer_label()} score</h3>\n'
            f'<p style="margin:0 0 0.5em"><a class="download" '
            f'href="{_dl_href("top1000_crispr_bulge.tsv")}" download>&#11015; Download this '
            f'table &mdash; top-1000 by {scorer_label()}, on its own alignment '
            f'(curated TSV)</a></p>\n'
            # say whose alignment this is. The same site is ranked in both tables and
            # the two aligners can place one haplotype a base or two apart, so a reader
            # comparing the tables row by row needs to know which alignment each shows.
            f'<p style="margin:0 0 0.6em;font-size:0.88em;color:#4a5568">This table '
            f'<b>re-ranks the same search</b> as the one above &mdash; a different '
            f'ordering of the same off-targets, not a second search. (The two row SETS '
            f'are not identical: each is a top-1000 by its own score, and the carrier '
            f'gate demotes on each axis separately, and this table excludes a site whose '
            f'{scorer_label()} alignment needs 1 edit or none &mdash; the table above '
            f'excludes on the CFD alignment\'s.) Its alignment, mismatches and bulges '
            f'are <b>this row&rsquo;s {scorer_label()} alignment</b> (the one the score '
            f'belongs to), which may begin a base or two from the Position shown, that '
            f'being the site&rsquo;s coordinate throughout this report. <b>CFD</b> stays '
            f'the CFD alignment&rsquo;s score for the same site: the integrator writes '
            f'no CFD on the {scorer_label()} projection. The <b>Observed</b> verdict is '
            f'this axis&rsquo;s carrier-gate result, so it describes the variants shown '
            f'here (its wording names CFD, which is the gate&rsquo;s own phrasing on '
            f'both axes). Because <b>Variant</b>, <b>REF/ALT_origin</b>, <b>AF</b> and '
            f'<b>Observed</b> are this axis&rsquo;s while <b>CFD</b> is the other '
            f'one&rsquo;s, a site the two aligners resolve differently can read '
            f'<code>REF/ALT_origin = REF</code> with a dash for Variant and still carry '
            f'a CFD a variant allele produced &mdash; visible as a <b>CFD</b> above '
            f'<b>CFD_ref</b>. The row above in the CFD table is that site&rsquo;s '
            f'variant view.</p>\n'
            + table_crispr_bulge_html
        )

    return f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(job_id)} CRISPRme+ off-target assessment report</title>
<style>{_CSS}</style>
{bg_style}
</head><body>
<div class="page">

<div class="report-header">
{logo_html}
<div class="titles">
<h1>Off-target assessment report</h1>
<p class="subtitle">CRISPRme+ &mdash; genome-wide off-target prediction accounting
for human genetic variation</p>
</div>
</div>

<h2>1. Summary</h2>
{summary_matrix_html}
{inputs_criteria_html}
{perfect_banner}

<h2>2. Key graphical report</h2>
<p class="caption">Reference vs variant off-target scores across the top-ranked
candidates. The same scatter is shown under multiple
rankings so the highest-scoring sites and the highest-variant-effect sites are
both foregrounded.</p>
{plots_exclusion_note}
{scatter_block}

<h2>3. Reference vs population origin</h2>
<div class="plot"><img alt="Reference vs population origin" src="{pop_uri}"></div>
<p class="caption">Left: reference vs variant-created off-target counts at the
run's selected parameters. Right: variant-created sites broken down by
superpopulation (or dataset provenance when superpopulation mapping is
unavailable). A site is counted once per group with at least one carrier.</p>

<h2>4. Recommended validation panel</h2>
{validation_html}
{next_steps_html}

<h2>5. Downloads</h2>
<p>{raw_download}
  <a class="download" href="{_dl_href(top1000_name)}" download>Top-1000 by CFD (curated TSV)</a>{top1000_cb_download}{panel_download}{hvdr_download}{cooc_download}{snp_snp_download}{indel_af_download}{observed_haplotypes_download}{gate_download}
</p>{tier_download_html}
{hvdr_callout}
{cooc_callout}
{snp_snp_callout}
{indel_af_callout}
{observed_haplotypes_callout}
<p class="caption">All files are bundled alongside this HTML in the same ZIP;
the links resolve after unzipping on any machine. The top-1000 TSV, the panel,
and the per-tier subsets share the SAME curated, readable columns as the table
below.{raw_caption}{panel_caption}{tier_caption}</p>

<p class="caption" style="border-left:4px solid #2b6cb0;padding-left:0.7em;background:#eef6ff">
<strong>Need more detail?</strong> The interactive CRISPRme+ web interface goes beyond
this static report: it can generate a <strong>personalized off-target report for any
individual included in the variant panel</strong> (using that person's specific
genotypes), let you explore per-sample and per-population results interactively, and
run analyses against a <strong>custom personal genome assembly</strong>. Launch it
locally with <code>crisprme.py web-interface</code>.</p>

<h2>6. Top 1000 putative off-targets</h2>
{observed_haplotypes_table_note}
<h3 style="margin:0.6em 0 0.3em 0">Ranked by CFD score</h3>
<p style="margin:0 0 0.5em"><a class="download" href="{_dl_href(top1000_name)}" download>&#11015; Download this table &mdash; top-1000 by CFD, on its own alignment (curated TSV)</a></p>
{table_exclusion_note}
{table_html}
{crispr_bulge_block}
{unobserved_html}

{legend_section}

{footer_html}

</div>
{observed_haplotypes_modals}
</body></html>
"""


def build_footer(meta, version, tsv_basename):
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    crisprme_version = version or meta.get("version") or "n/a"
    return f"""<footer>
<p class="license"><strong>License and permitted use.</strong> CRISPRme+ is licensed
under the <strong>MGB Open Access License 1.0 (MGBOA&nbsp;1.0)</strong>. Use of the
CRISPRme+ software, and of this report, is permitted only for
<strong>non-commercial, non-revenue-generating academic purposes</strong>. By using or
relying on this report, you agree that your use is limited to non-commercial,
non-revenue-generating academic purposes. <strong>Any commercial or for-profit use,
whether of the CRISPRme+ software or of any result or report it produces, including use
in a clinical trial, product, or development program, and regardless of who ran the
software, requires a commercial license.</strong> This notice may not be removed. Full
license terms:
<a href="https://github.com/MGB-Open-Science-Program-Office/open-science-license-library/blob/main/Open-Access-License-1.0/mgb-open-access-license-1.0.md">MGBOA&nbsp;1.0</a>.
To obtain a commercial license, contact
<a href="mailto:lpinello@mgh.harvard.edu">Luca Pinello (lpinello@mgh.harvard.edu)</a>.</p>
<p class="disclaimer">{_esc(DISCLAIMER)}</p>
<p class="feedback">Feedback or a bug to report? Please open an issue at
<a href="https://github.com/pinellolab/crisprme-plus/issues">github.com/pinellolab/crisprme-plus/issues</a>.</p>
<p>CRISPRme+ version: {_esc(crisprme_version)}
&nbsp;&middot;&nbsp; report generator v{_esc(REPORT_GENERATOR_VERSION)}
&nbsp;&middot;&nbsp; generated {_esc(stamp)}
&nbsp;&middot;&nbsp; source: {_esc(tsv_basename)}</p>
</footer>"""


# --------------------------------------------------------------------------- #
# TSV resolution
# --------------------------------------------------------------------------- #
def resolve_integrated_tsv(result_dir, safe_root=None):
    """Find the finalized integrated_results TSV in a result folder.

    Matches results_page.py:2298-2300 (glob ``*integrated_results.tsv``). Prefers
    the renamed ``<guide>+..._integrated_results.tsv`` over the intermediate
    ``.bestMerge.txt.integrated_results.tsv``. ``safe_root``: the web results pages'
    data folder, the folder then listed as safe_files reaches it from there
    (``_open_text``).
    """
    if safe_root is not None:
        candidates = safe_files.glob(result_dir, "*integrated_results.tsv", safe_root)
        candidates += safe_files.glob(result_dir, "*integrated_results.tsv.gz", safe_root)
    else:
        candidates = sorted(
            glob.glob(os.path.join(result_dir, "*integrated_results.tsv"))
        )
        candidates += sorted(
            glob.glob(os.path.join(result_dir, "*integrated_results.tsv.gz"))
        )
    if not candidates:
        return None
    candidates.sort(key=lambda p: ("bestMerge" in os.path.basename(p), p))
    return candidates[0]


def _job_id_from(result_dir, tsv_path):
    if result_dir:
        jid = os.path.basename(os.path.normpath(result_dir))
        if jid:
            return jid
    base = os.path.basename(tsv_path)
    for suffix in ("_integrated_results.tsv.gz", "_integrated_results.tsv"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return os.path.splitext(base)[0]


def _default_samplesid_dir(result_dir):
    """Best-effort samplesID directory near the install (never required)."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = []
    if result_dir:
        candidates.append(os.path.join(result_dir, "samplesIDs"))
        candidates.append(os.path.join(result_dir, "..", "..", "samplesIDs"))
    candidates.append(os.path.join(here, "..", "samplesIDs"))
    candidates.append(os.path.join(here, "..", "test", "data", "samplesIDs"))
    candidates.append(os.path.join(os.getcwd(), "samplesIDs"))
    for cand in candidates:
        if cand and os.path.isdir(cand):
            return cand
    return None


def _package_version():
    """Best-effort CRISPRme version for the footer.

    Order: (1) installed package metadata (pip/conda), then (2) the canonical
    ``version = "X"`` assignment in the sibling ``crisprme.py`` -- the source /
    Docker install case, where CRISPRme is laid down by ``COPY .`` and has NO
    package metadata, so importlib.metadata fails and the footer used to read
    "n/a". Returns None only if neither is available.
    """
    try:
        from importlib.metadata import PackageNotFoundError, version as _v

        try:
            return _v("CRISPRme")
        except PackageNotFoundError:
            pass
    except Exception:  # noqa: BLE001
        pass
    # source / Docker install: parse the canonical version out of crisprme.py.
    # PostProcess/ sits under the source root (../crisprme.py) and, in the
    # Bioconda/Docker bin layout, crisprme.py is also copied alongside -- try both.
    try:
        import re

        here = os.path.dirname(os.path.abspath(__file__))
        for cand in (
            os.path.join(here, os.pardir, "crisprme.py"),
            os.path.join(here, "crisprme.py"),
        ):
            if os.path.isfile(cand):
                with open(cand, "r", errors="replace") as fh:
                    for line in fh:
                        m = re.match(r'version\s*=\s*["\']([^"\']+)["\']', line)
                        if m:
                            return m.group(1)
    except Exception:  # noqa: BLE001
        pass
    return None


def _crispritz_version():
    """Best-effort version of the search engine that actually ran, or None.

    Read from the ``VERSION = "X"`` assignment in the ``crispritz.py`` on PATH --
    the engine this install would invoke -- by parsing rather than executing, so
    nothing can write to stderr (fatal to the enclosing stage) and the report
    cannot be slowed by a subprocess. Returns None when the engine is not on PATH,
    in which case the manifest names no version instead of guessing one.
    """
    try:
        import re
        import shutil

        exe = shutil.which("crispritz.py")
        if not exe:
            return None
        with open(exe, "r", errors="replace") as fh:
            for line in fh:
                m = re.match(r'VERSION\s*=\s*["\']([^"\']+)["\']', line)
                if m:
                    return m.group(1)
    except Exception:  # noqa: BLE001
        pass
    return None


# --------------------------------------------------------------------------- #
# Observed-haplotypes companion (report-layer only)
# --------------------------------------------------------------------------- #
# Column names in the finalized integrated_results / alt-alignments files. Read by
# NAME (never by index) so a schema reorder cannot silently shift a value. The
# two files share the SAME 3-axis header.
_OH_CFD_ORIGIN = "REF/ALT_origin_(highest_CFD)"
_OH_CFD_VARSET = "Variant_info_genome_(highest_CFD)"
_OH_CFD_RSID = "Variant_rsID_(highest_CFD)"
_OH_CFD_MAF = "Variant_MAF_(highest_CFD)"
_OH_CFD_SAMPLES = "Variant_samples_(highest_CFD)"
_OH_CFD_MM = "Mismatches_(highest_CFD)"
_OH_CFD_BULGES = "Bulges_(highest_CFD)"
_OH_CFD_BTYPE = "Bulge_type_(highest_CFD)"
_OH_CFD_SCORE = "CFD_score_(highest_CFD)"
_OH_CFD_ALNALT = "Aligned_protospacer+PAM_ALT_(highest_CFD)"
_OH_CFD_ALNSP = "Aligned_spacer+PAM_(highest_CFD)"
_OH_CB_ALNSP = "Aligned_spacer+PAM_(highest_CRISPR_BULGE)"
# The CRISPR-Bulge axis's OWN coordinates. _OH_START/_OH_STRAND are the highest-CFD
# ones and are what the site clustering and the emitted Site_start use -- left exactly
# as they are. These are read ONLY to key the phase join, because the two axes are
# independent projections and can place the same haplotype at different starts (about
# 6% of rows on a real run). Keying a CRISPR-Bulge observation with the CFD coordinate
# looks up the wrong companion row and reports a label the scan wrote as "not-recorded".
_OH_CB_START = "Start_coordinate_(highest_CRISPR_BULGE)"
_OH_CB_STRAND = "Strand_(highest_CRISPR_BULGE)"
_OH_CB_ORIGIN = "REF/ALT_origin_(highest_CRISPR_BULGE)"
_OH_CB_VARSET = "Variant_info_genome_(highest_CRISPR_BULGE)"
_OH_CB_SAMPLES = "Variant_samples_(highest_CRISPR_BULGE)"
_OH_CB_MAF = "Variant_MAF_(highest_CRISPR_BULGE)"
_OH_CB_SCORE = "CRISPR_BULGE_score_(highest_CRISPR_BULGE)"
_OH_CB_ALNALT = "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)"
_OH_CB_RSID = "Variant_rsID_(highest_CRISPR_BULGE)"
_OH_CB_MM = "Mismatches_(highest_CRISPR_BULGE)"
_OH_CB_BULGES = "Bulges_(highest_CRISPR_BULGE)"
_OH_CB_BTYPE = "Bulge_type_(highest_CRISPR_BULGE)"
# NOTE: the CB observation deliberately reuses the CFD-axis `start` (_OH_START) so the
# CFD and CRISPR-Bulge observations of the same physical site co-cluster; a per-axis
# start can differ by a small anchor shift and would split the site.
_OH_CHROM = "Chromosome"
_OH_SPACER = "Spacer+PAM"
_OH_START = "Start_coordinate_(highest_CFD)"
_OH_STRAND = "Strand_(highest_CFD)"

_OH_NA = {"", "na", "n", ".", "nan", "none", "-1", "no_samples"}


def _oh_get(row, key, default="NA"):
    """Read a column from a pandas row/dict by NAME, tolerating absence/NaN."""
    try:
        val = row[key]
    except (KeyError, IndexError, TypeError):
        return default
    if val is None:
        return default
    try:
        if val != val:  # NaN
            return default
    except Exception:  # noqa: BLE001
        pass
    return val


def _oh_norm_varset(raw):
    """Normalize a variant set so the SAME set matches across axes/rows regardless
    of order: split on ',', drop blanks, sort, rejoin. Returns "" for a non-set."""
    s = str(raw).strip()
    if s.lower() in _OH_NA:
        return ""
    parts = [p.strip() for p in s.split(",") if p.strip()]
    if not parts:
        return ""
    return ",".join(sorted(parts))


def _oh_is_real(raw):
    """True when ``raw`` is a real variant set (not "", "NA", "." etc.)."""
    return str(raw).strip().lower() not in _OH_NA


def _oh_count_carriers(samples):
    """Count comma-split non-empty, non-NA/'.' sample tokens (0 if none)."""
    s = str(samples).strip()
    if s.lower() in _OH_NA:
        return 0
    return sum(
        1 for tok in s.split(",")
        if tok.strip() and tok.strip().lower() not in {"na", ".", "no_samples"}
    )


def build_observed_haplotypes_companion(df, integrated_tsv, result_dir, staging,
                                        merge_window, top_df=None, report_full=False,
                                        top_df_cb=None):
    """Bundle ``observed_haplotypes.tsv``: one row per DISTINCT observed variant
    haplotype at every off-target SITE the report shows, however few it carries.

    Combines the per-cluster REPRESENTATIVE rows from ``df`` (the finalized
    integrated_results frame) with the sibling ``*all_results_with_alternative_
    alignments.tsv`` (the non-best per-locus alignments), both sharing the same
    3-axis header. From each row it extracts up to two haplotype observations (the
    highest-CFD and the highest-CRISPR_BULGE axis), keeping only ``alt`` ones with
    a real variant set. Observations are grouped into SITES (same chrom/strand/
    spacer, single-linkage clustered by ``start`` within ``merge_window`` bp),
    merged by normalized variant set into one record carrying both scores. Every
    site is emitted; until 2.10.2 a site needed >=2 distinct variant sets, which
    dropped 471 of 646 sites on a real 4/1/1 run.

    Returns a 3-tuple ``(name, rows, site_map)``: the bundled filename
    ("observed_haplotypes.tsv") / emitted row dicts / a ``(chrom, start) -> list of
    that site's haplotype row dicts`` map when >=1 row is written, else
    ``(None, [], {})``. Never raises -- any error is logged and swallowed, so the
    report is never aborted (mirrors the other companion-bundling blocks).
    """
    try:
        import observed_haplotypes_companion as oh_writer

        # ---- 1. combined row source: representatives + alt-alignments -------
        # The alt-alignments carry the per-site haplotypes the best-merge collapses.
        # Prefer the raw .tsv; if a default complete-search has since removed it
        # (intermediate cleanup, --keep-intermediates off), fall back to the kept .zip
        # (which holds the same .tsv) so a later standalone generate-report still sees the
        # full per-site haplotype set instead of silently collapsing to representatives.
        # SCOPE: the per-site modals only consult site_map for the TOP-1000 displayed
        # sites, so for the slim report restrict the scan to rows near those sites and
        # STREAM the alt-alignments in chunks. Loading the whole (often 30+ GB on a dense
        # per-sample run) alt file and materializing every row via to_dict() is what
        # exploded memory; the full download (--report-full) still keeps every site.
        import bisect as _bisect
        _top_index = None
        _top_exact = None
        # THE SCOPE IS BOTH TABLES. ``top_df`` is the CFD-ranked top-1000; the report
        # also shows a CRISPR-Bulge-ranked top-1000 over the SAME search, and this
        # file's own header says it "serves the CFD-ranked AND the CRISPR-Bulge-ranked
        # report views". Scoped to the CFD frame alone it covered 453/453 of that
        # table's variant sites but only 96 of the CRISPR-Bulge table's 440 -- so the
        # Observed link of two thirds of that table's rows had no haplotypes behind it,
        # and the header's claim was two-thirds false. The union is the honest scope.
        # ``top_df_cb`` is optional so an older caller keeps working.
        _scope_frames = [f for f in (top_df, top_df_cb) if f is not None]
        if _scope_frames and not report_full:
            _top_index = {}
            for _tr in [r for _f in _scope_frames for r in _f.to_dict("records")]:
                try:
                    _ts = int(float(str(_oh_get(_tr, _OH_START, "")).strip()))
                except (TypeError, ValueError):
                    continue
                _top_index.setdefault(
                    (str(_oh_get(_tr, _OH_CHROM, "")), str(_oh_get(_tr, _OH_STRAND, "NA")),
                     str(_oh_get(_tr, _OH_SPACER, "NA"))), []).append(_ts)
            for _k in _top_index:
                _top_index[_k].sort()
            # exact-membership twin of _top_index: _keep_site wants the sorted list for
            # its bisect, the site anchor wants O(1) "is this start a table row's".
            _top_exact = {_k: set(_v) for _k, _v in _top_index.items()}
        _top_chroms = {_k[0] for _k in _top_index} if _top_index is not None else None

        def _keep_site(chrom, strand, spacer, start, tol=50):
            if _top_index is None:
                return True                       # full build keeps every site
            arr = _top_index.get((chrom, strand, spacer))
            if not arr:
                return False
            i = _bisect.bisect_left(arr, start)
            return any(0 <= j < len(arr) and abs(arr[j] - start) <= tol
                       for j in (i - 1, i))

        def _filter_chunk(_ch):
            # vectorized pre-filter: for the slim report keep only rows near a top-1000
            # site BEFORE the expensive per-row to_dict, so a 30+ GB alt file is scanned,
            # not materialized (verified byte-identical output to the unfiltered path, ~2.5x
            # faster). Returns the (usually tiny) kept subframe.
            if _top_index is None or _ch is None or _ch.empty:
                return _ch
            if not ({_OH_CHROM, _OH_STRAND, _OH_SPACER, _OH_START} <= set(_ch.columns)):
                return _ch
            _ch = _ch[_ch[_OH_CHROM].astype(str).isin(_top_chroms)]
            if _ch.empty:
                return _ch
            _sv = pd.to_numeric(_ch[_OH_START], errors="coerce")
            _mask = [
                (_v == _v) and _keep_site(str(_c), str(_sd), str(_sp), int(_v))
                for _c, _sd, _sp, _v in zip(
                    _ch[_OH_CHROM].astype(str), _ch[_OH_STRAND].astype(str),
                    _ch[_OH_SPACER].astype(str), _sv)
            ]
            return _ch[_mask]

        def _read_tsv_chunks(_fh_or_path):
            for _ch in pd.read_csv(_fh_or_path, sep="\t", dtype=str, na_filter=False,
                                   low_memory=False, chunksize=200000):
                yield _filter_chunk(_ch)

        def _read_zip_chunks(_zpath, _suffix):
            import zipfile
            with zipfile.ZipFile(_zpath) as _zf:
                _member = next((n for n in _zf.namelist() if n.endswith(_suffix)), None)
                if _member is not None:
                    with _zf.open(_member) as _mh:
                        for _c in _read_tsv_chunks(_mh):
                            yield _c

        def _frame_source():
            yield _filter_chunk(df)               # representatives (already in memory)
            _alt_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)

            def _first(pat):
                _hits = sorted(glob.glob(os.path.join(_alt_dir, pat)))
                return _hits[0] if _hits else None

            # Source priority: the pre-reduced observed-haplotypes SIDECAR
            # (make_oh_sidecar.py, written at search time) is only the alt-origin rows --
            # a strict SUPERSET of what we keep here -- so re-applying the exact per-row
            # filter + clustering below yields a BYTE-IDENTICAL observed_haplotypes.tsv
            # while reading a fraction of the 30+ GB alt file. Prefer the uncompressed
            # sidecar, then the small kept sidecar .zip, then the full alt .tsv/.zip
            # (older result dirs with no sidecar).
            try:
                _sc_tsv = _first("*_observed_haplotypes_raw.tsv")
                _sc_zip = _first("*_observed_haplotypes_raw.zip")
                _alt_tsv = _first("*all_results_with_alternative_alignments.tsv")
                _alt_zip = _first("*all_results_with_alternative_alignments.zip")
                if _sc_tsv:
                    yield from _read_tsv_chunks(_sc_tsv)
                elif _sc_zip:
                    yield from _read_zip_chunks(_sc_zip, "_observed_haplotypes_raw.tsv")
                elif _alt_tsv:
                    yield from _read_tsv_chunks(_alt_tsv)
                elif _alt_zip:
                    yield from _read_zip_chunks(
                        _alt_zip, "all_results_with_alternative_alignments.tsv")
            except Exception as exc:  # noqa: BLE001 - alt source optional
                sys.stderr.write(
                    f"generate-report: observed_haplotypes alt-alignments unreadable "
                    f"({exc}); using representatives only\n")

        # ---- 2. extract haplotype observations (alt-only, real variant set) --
        observations = []  # list of obs dicts
        for frame in _frame_source():
            for _rec in frame.to_dict("records"):
                chrom = str(_oh_get(_rec, _OH_CHROM, ""))
                strand = str(_oh_get(_rec, _OH_STRAND, "NA"))
                spacer = str(_oh_get(_rec, _OH_SPACER, "NA"))
                try:
                    start = int(float(str(_oh_get(_rec, _OH_START, "")).strip()))
                except (TypeError, ValueError):
                    continue  # no usable coordinate -> cannot site-cluster it
                if not _keep_site(chrom, strand, spacer, start):
                    continue  # slim report: only sites near the top-1000 displayed rows

                # highest-CFD axis observation
                cfd_origin = str(_oh_get(_rec, _OH_CFD_ORIGIN, "")).strip().lower()
                cfd_varset = _oh_get(_rec, _OH_CFD_VARSET, "")
                if cfd_origin == "alt" and _oh_is_real(cfd_varset):
                    observations.append({
                        "chrom": chrom, "strand": strand, "spacer": spacer,
                        "start": start,
                        "varset": _oh_norm_varset(cfd_varset),
                        "rsids": _oh_get(_rec, _OH_CFD_RSID, "NA"),
                        "maf": _oh_get(_rec, _OH_CFD_MAF, "NA"),
                        "samples": _oh_get(_rec, _OH_CFD_SAMPLES, "NA"),
                        "mm": _oh_get(_rec, _OH_CFD_MM, "NA"),
                        "bulges": _oh_get(_rec, _OH_CFD_BULGES, "NA"),
                        "bulge_type": _oh_get(_rec, _OH_CFD_BTYPE, "NA"),
                        "aligned": _oh_get(_rec, _OH_CFD_ALNALT, "NA"),
                        "aln_spacer": _oh_get(_rec, _OH_CFD_ALNSP, "NA"),
                        "key_start": str(_oh_get(_rec, _OH_START, "")).strip(),
                        "key_strand": str(_oh_get(_rec, _OH_STRAND, "NA")).strip(),
                        "cfd": _oh_get(_rec, _OH_CFD_SCORE, None),
                        "crispr_bulge": None,
                        "axis": "cfd",
                    })

                # highest-CRISPR_BULGE axis observation
                cb_origin = str(_oh_get(_rec, _OH_CB_ORIGIN, "")).strip().lower()
                cb_varset = _oh_get(_rec, _OH_CB_VARSET, "")
                if cb_origin == "alt" and _oh_is_real(cb_varset):
                    observations.append({
                        "chrom": chrom, "strand": strand, "spacer": spacer,
                        "start": start,
                        "varset": _oh_norm_varset(cb_varset),
                        "rsids": _oh_get(_rec, _OH_CB_RSID, "NA"),
                        "maf": _oh_get(_rec, _OH_CB_MAF, "NA"),
                        "samples": _oh_get(_rec, _OH_CB_SAMPLES, "NA"),
                        "mm": _oh_get(_rec, _OH_CB_MM, "NA"),
                        "bulges": _oh_get(_rec, _OH_CB_BULGES, "NA"),
                        "bulge_type": _oh_get(_rec, _OH_CB_BTYPE, "NA"),
                        "aligned": _oh_get(_rec, _OH_CB_ALNALT, "NA"),
                        "aln_spacer": _oh_get(_rec, _OH_CB_ALNSP, "NA"),
                        "key_start": str(_oh_get(_rec, _OH_CB_START, "")).strip(),
                        "key_strand": str(_oh_get(_rec, _OH_CB_STRAND, "NA")).strip(),
                        "cfd": None,
                        "crispr_bulge": _oh_get(_rec, _OH_CB_SCORE, None),
                        "axis": "cb",
                    })

        if not observations:
            return None, [], {}

        # ---- 3. group observations into SITES -------------------------------
        # group by (chrom, strand, spacer), sort by start, single-linkage cluster
        # consecutive observations within merge_window bp of the running cluster max.
        try:
            window = int(merge_window)
        except (TypeError, ValueError):
            window = 3
        groups = {}
        for obs in observations:
            groups.setdefault((obs["chrom"], obs["strand"], obs["spacer"]), []).append(obs)

        sites = []  # list of (site_start, [obs, ...])
        for _key, obs_list in groups.items():
            obs_list.sort(key=lambda o: o["start"])
            cluster = []
            cluster_max = None
            for obs in obs_list:
                if cluster and obs["start"] - cluster_max > window:
                    sites.append(cluster)
                    cluster = []
                    cluster_max = None
                cluster.append(obs)
                cluster_max = obs["start"] if cluster_max is None else max(cluster_max, obs["start"])
            if cluster:
                sites.append(cluster)

        # ---- 4+5. merge by variant set within a site; emit sites with >=2 ---
        def _score_val(x):
            """Float score or None; "NA"/sentinel -> None.

            A NEGATIVE value is the CRISPR-Bulge out-of-domain SENTINEL (-1.0 for a
            site with >=2 bulges, outside the model's single-bulge domain); it is NOT
            a real score, so it reads as "not scored" (None -> "NA" in the companion),
            not a literal -1. CFD is always in [0,1] so this never affects CFD.
            """
            if x is None:
                return None
            s = str(x).strip()
            if s.lower() in _OH_NA:
                return None
            try:
                v = float(s)
            except ValueError:
                return None
            return None if v < 0 else v

        rows = []
        # site_map maps any constituent observation's (chrom, start) -> the list of
        # companion row dicts for that SITE (so a report table row, keyed by its raw
        # (Chromosome, Start_coordinate_(highest_CFD)), can find every observed
        # haplotype at its site to populate the per-site modal).
        # ONE read of the phase companions for the whole report. The coarse set is every
        # (chromosome, start) the integrated frame names on any axis, so a row whose
        # CRISPR-Bulge alignment sits at a different start than its CFD alignment is still
        # matched -- those differ on about 6% of rows, and keying the pre-filter on one
        # axis alone would drop exactly those.
        _coarse = set()
        for _c in ("Chromosome",):
            if _c not in df.columns:
                break
        else:
            _chroms = df["Chromosome"].astype(str).tolist()
            for _startcol in ("Start_coordinate_(highest_CFD)",
                              "Start_coordinate_(fewest_mm+b)",
                              "Start_coordinate_(highest_CRISPR_BULGE)"):
                if _startcol in df.columns:
                    for _ch, _st in zip(_chroms, df[_startcol].astype(str).tolist()):
                        _coarse.add((_ch.strip(), _st.strip()))
        _phase = load_phase_labels(
            result_dir or os.path.dirname(os.path.abspath(integrated_tsv)), _coarse)

        site_map = {}
        for cluster in sites:
            # THE COORDINATE THE TABLE SHOWS, not the cluster's leftmost member.
            # The top-1000 tables key a site on Start_coordinate_(highest_CFD) -- the
            # start of the highest-CFD alignment -- while this used min(start) over the
            # whole merge window. On a real run the two differed on 184 of 905 rows, so
            # a reader joining this file to top1000.tsv on (Chromosome, Position)
            # silently lost 97 of its 453 variant rows, and the column named a
            # coordinate no row anywhere shows. Same defect the modal heading was fixed
            # for in 2.10.2; it survived in the FILE because the heading takes the
            # clicked row's coordinate while this column did not.
            #
            # Falls back to the old leftmost member when the cluster has no CFD-axis
            # observation at all (a CRISPR-Bulge-only site): there is no table
            # coordinate to agree with, and a site still needs one key.
            # PREFER A COORDINATE A TABLE ROW ACTUALLY SHOWS. The cluster also holds
            # alt-ALIGNMENT observations, which never become table rows, so "the
            # highest-CFD observation" alone still named a coordinate appearing in
            # neither table on 68 of 1,144 sites. Among the observations whose start
            # IS a top-table start, take the highest-CFD one; fall back to the
            # highest-CFD observation of the cluster, and to its leftmost member when
            # there is no CFD axis at all (a CRISPR-Bulge-only site), because a site
            # still needs a key.
            _anchor = _anchor_cfd = None
            _shown = _shown_cfd = None
            for o in cluster:
                _v = _score_val(o.get("cfd"))
                _v = _v if _v is not None else float("-inf")
                _is_cfd = o.get("axis") == "cfd"
                if _is_cfd and (_anchor is None or _v > _anchor_cfd):
                    _anchor, _anchor_cfd = o["start"], _v
                if _top_exact is not None:
                    _arr = _top_exact.get((o["chrom"], o["strand"], o["spacer"]))
                    if _arr and o["start"] in _arr and (
                            _shown is None or (_is_cfd and _v > _shown_cfd)):
                        _shown, _shown_cfd = o["start"], _v
            if _shown is not None:
                site_start = _shown
            elif _anchor is not None:
                site_start = _anchor
            else:
                site_start = min(o["start"] for o in cluster)
            by_varset = {}  # normalized varset -> merged record
            for obs in cluster:
                vs = obs["varset"]
                rec = by_varset.get(vs)
                if rec is None:
                    rec = {
                        "chrom": obs["chrom"], "strand": obs["strand"],
                        "spacer": obs["spacer"], "varset": vs,
                        "cfd": None, "crispr_bulge": None,
                        "rsids": "NA", "maf": "NA", "samples": "NA",
                        "mm": "NA", "bulges": "NA", "bulge_type": "NA",
                        "aligned": "NA", "aligned_cb": "NA",
                        "_has_cfd_axis": False,
                        # BEST-wins, not first-wins: the numeric high-water marks that
                        # decide which observation's score and geometry the record keeps
                        "_cfd_num": None, "_cb_num": None, "_cfd_axis_num": None,
                        "_cb_axis_num": None,
                    }
                    by_varset[vs] = rec
                # One phase key PER CONTRIBUTING OBSERVATION, not one per record. The
                # three alignment blocks are independent projections: a haplotype named on
                # the CRISPR-Bulge axis can sit at a different start, strand and alignment
                # than the same haplotype on the CFD axis. Keying the record by whichever
                # observation happened to arrive first would look up the wrong row and
                # render a label the scan DID write as "not-recorded" -- a false statement
                # about the scan's own output.
                rec.setdefault("_phase_keys", []).append(_phase_key(
                    obs["chrom"],
                    obs.get("key_start") or obs.get("start", ""),
                    obs.get("key_strand") or obs["strand"],
                    obs.get("aln_spacer", "NA"), obs.get("aligned", "NA"), vs))
                # KEEP THE HIGHEST SCORE OF THE VARIANT SET, not the first one seen.
                # The observations were sorted by coordinate above, so "first" meant
                # LEFTMOST: a site whose alignments span the merge window kept the
                # leftmost alignment's score while the table row kept the highest-CFD
                # one. On a real 2.10.2 run that printed CRISPR-Bulge 2.26e-18 beside
                # above_threshold=yes on the same row -- the verdict (computed on the
                # best alignment by _enrich_with_scores) contradicting the score next
                # to it, so a reader filtering on the score discarded a flagged risk.
                _cfd_v = _score_val(obs.get("cfd"))
                if _cfd_v is not None and (rec["_cfd_num"] is None
                                           or _cfd_v > rec["_cfd_num"]):
                    rec["cfd"], rec["_cfd_num"] = obs["cfd"], _cfd_v
                _cb_v = _score_val(obs.get("crispr_bulge"))
                if _cb_v is not None and (rec["_cb_num"] is None
                                          or _cb_v > rec["_cb_num"]):
                    rec["crispr_bulge"], rec["_cb_num"] = obs["crispr_bulge"], _cb_v
                    # KEEP THE ALIGNMENT THAT PRODUCED IT. The row's single alignment
                    # column follows the best CFD, so without this the CRISPR-Bulge
                    # number beside it belonged to an alignment the file did not carry
                    # -- 63% of rows on a real run hold both scores, and the two best
                    # alignments are not always the same one. Written as its own
                    # column so each score sits beside the alignment it was computed on.
                    rec["aligned_cb"] = obs.get("aligned", "NA")
                # carriers/maf/rsids/mm/bulges/bulge_type from the CFD-axis obs if
                # present, else the CB-axis obs (don't let a CB obs clobber CFD data)
                # the geometry travels with the score it belongs to: take the CFD-axis
                # observation with the HIGHEST CFD, so the alignment shown is the one
                # whose number is shown. An unscored CFD-axis obs still seeds the record
                # (it is better than "NA"), and a later scored one replaces it.
                _cfd_axis_v = _cfd_v if _cfd_v is not None else float("-inf")
                if obs["axis"] == "cfd" and (not rec["_has_cfd_axis"]
                                             or _cfd_axis_v > rec["_cfd_axis_num"]):
                    rec["_cfd_axis_num"] = _cfd_axis_v
                    rec["rsids"] = obs["rsids"]
                    rec["maf"] = obs["maf"]
                    rec["samples"] = obs["samples"]
                    rec["mm"] = obs["mm"]
                    rec["bulges"] = obs["bulges"]
                    rec["bulge_type"] = obs["bulge_type"]
                    rec["aligned"] = obs["aligned"]
                    rec["aln_spacer"] = obs.get("aln_spacer", "NA")
                    rec["row_start"] = obs.get("start", "")
                    rec["_has_cfd_axis"] = True
                elif obs["axis"] == "cb" and not rec["_has_cfd_axis"]:
                    # fill only what is still unset (so a later CFD obs can override).
                    # The CB obs carries its own real mm/bulges/bulge_type/rsIDs, so a
                    # varset that only ever appears on the CRISPR-Bulge axis keeps its
                    # geometry instead of showing NA.
                    #
                    # ON A BETTER CB, REPLACE IT. Maxing the score while leaving the
                    # geometry at the leftmost observation would print a score the
                    # displayed alignment cannot produce -- 0.90 beside a 6-mismatch
                    # alignment whose own score was 1e-10. That is the defect this
                    # merge was changed to remove, so it must not reappear on the axis
                    # the CFD branch does not cover.
                    _cb_axis_v = _cb_v if _cb_v is not None else float("-inf")
                    _cb_better = (rec["_cb_axis_num"] is None
                                  or _cb_axis_v > rec["_cb_axis_num"])
                    if _cb_better:
                        rec["_cb_axis_num"] = _cb_axis_v
                    if _cb_better or str(rec["maf"]).lower() in _OH_NA:
                        rec["maf"] = obs["maf"]
                    if _cb_better or str(rec["samples"]).lower() in _OH_NA:
                        rec["samples"] = obs["samples"]
                    if _cb_better or str(rec["rsids"]).lower() in _OH_NA:
                        rec["rsids"] = obs["rsids"]
                    if _cb_better or str(rec["mm"]).lower() in _OH_NA:
                        rec["mm"] = obs["mm"]
                    if _cb_better or str(rec["bulges"]).lower() in _OH_NA:
                        rec["bulges"] = obs["bulges"]
                    if _cb_better or str(rec["bulge_type"]).lower() in _OH_NA:
                        rec["bulge_type"] = obs["bulge_type"]
                    if _cb_better or str(rec["aligned"]).lower() in _OH_NA:
                        rec["aligned"] = obs["aligned"]
                        # ASSIGNED, not setdefault: these travel WITH ``aligned``.
                        # A setdefault kept the first observation's spacer and
                        # coordinate beside an alignment the same branch had just
                        # replaced. Neither is read today -- the phase join moved to
                        # per-observation keys -- so this changes no output; it keeps
                        # the record internally consistent for whoever reads them next.
                        rec["aln_spacer"] = obs.get("aln_spacer", "NA")
                        rec["row_start"] = obs.get("start", "")

            # EVERY observed haplotype, including a site that has exactly one. The
            # file used to skip those ("need >=2 ... to be interesting"), which made
            # the report's "Download all observed haplotypes" button a false promise:
            # on the shipped example it served 175 of 646 sites,
            # and 471 further sites each had one real haplotype, carried by real
            # people, that appeared in no download at all. A site with one haplotype
            # is less INTERESTING to compare; it is not less real, and a reader
            # filtering for carriers or phase needs it.
            #
            # The per-site modal and its "N other observed haplotypes" link are
            # unaffected: both are gated on len(haps) >= 2 where the row is built,
            # because a lone haplotype has no OTHERS to show.

            emitted = []
            for rec in by_varset.values():
                cfd_num = _score_val(rec["cfd"])
                emitted.append({
                    "Chromosome": rec["chrom"],
                    "Site_start": site_start,
                    "Strand": rec["strand"],
                    "Spacer+PAM": rec["spacer"],
                    "Variant_info_genome": rec["varset"],
                    "Aligned_protospacer+PAM": rec["aligned"],
                    "Aligned_protospacer+PAM_CRISPR_Bulge": rec.get("aligned_cb", "NA"),
                    "rsIDs": rec["rsids"],
                    "Mismatches": rec["mm"],
                    "Bulges": rec["bulges"],
                    "Bulge_type": rec["bulge_type"],
                    "CFD": rec["cfd"] if cfd_num is not None else "NA",
                    "CRISPR_Bulge": (
                        rec["crispr_bulge"]
                        if _score_val(rec["crispr_bulge"]) is not None else "NA"
                    ),
                    "Origin": "alt",
                    # Honour --no-maf: when MAF is dropped from every curated export,
                    # the companion must not leak real allele frequencies either.
                    "AF": (
                        "NA" if _DROP_MAF
                        else (rec["maf"] if str(rec["maf"]).lower() not in _OH_NA else "NA")
                    ),
                    # The scan's own CONFIRMED/PUTATIVE label, joined from the
                    # companion it already writes. Three distinct states, never
                    # collapsed: the real label; "not-recorded" when a companion exists
                    # but does not name this row; and "not-computed-on-this-path" when
                    # the run wrote none at all (an older build, a reference-only search,
                    # a path where the dict-less branch never ran). A run that never
                    # computed phase must not read as PUTATIVE, and must not read blank.
                    "Phase": _phase_for(_phase, rec),
                    "N_carriers": _oh_count_carriers(rec["samples"]),
                    "Carriers": (
                        rec["samples"]
                        if str(rec["samples"]).lower() not in _OH_NA else "NA"
                    ),
                    "_cfd_sort": cfd_num,
                })
            # sort by CFD desc then N_carriers desc; "NA" (None) sorts last
            emitted.sort(
                key=lambda r: (
                    r["_cfd_sort"] is None,
                    -(r["_cfd_sort"] or 0.0),
                    -int(r["N_carriers"]),
                )
            )
            for r in emitted:
                r.pop("_cfd_sort", None)
                rows.append(r)
            # Register this SITE under EVERY constituent observation's (chrom, start)
            # so a report table row -- keyed by its raw (Chromosome,
            # Start_coordinate_(highest_CFD)) which is one of those observation starts
            # -- can look up the full list of observed haplotypes at its site. The
            # merged `start`/coordinate can differ per axis by a small anchor shift, so
            # we index by each observation's own start, not just the cluster min.
            for obs in cluster:
                site_map[(str(obs["chrom"]), str(obs["start"]))] = list(emitted)

        # ---- 6. write (or remove the empty file) ----------------------------
        out_path = os.path.join(staging, "observed_haplotypes.tsv")
        n = oh_writer.write_companion(out_path, rows)
        if n >= 1:
            # return the filename, the emitted rows (already sorted CFD desc, carriers
            # desc), AND the (chrom,start) -> site-haplotypes map so the HTML report can
            # render a per-site modal from the main table's Observed cell.
            return "observed_haplotypes.tsv", rows, site_map
        if os.path.isfile(out_path):
            os.remove(out_path)
        return None, [], {}
    except Exception as exc:  # noqa: BLE001 - never abort the report on this companion
        sys.stderr.write(
            f"generate-report: observed_haplotypes bundle unavailable: {exc}\n"
        )
        return None, [], {}


# --------------------------------------------------------------------------- #
# Public entry point
# --------------------------------------------------------------------------- #
def build_report(
    result_dir=None,
    integrated_tsv=None,
    out_zip=None,
    samplesid_dir=None,
    params_override=None,
    top_n=1000,
    drop_maf=False,
    report_full=False,
):
    """Build ``<jobid>_report.zip`` (report.html + integrated_results.tsv.gz +
    top1000.tsv).

    ``report_full`` (default False) controls the heavy "full-data" layer. The
    DEFAULT report is the SLIM, shareable layer -- report.html + the curated
    top-1000 (both scorers) + the validation panel + the small per-tier/CFD/
    CRISPR-Bulge subsets + the indel+SNP co-occurrence + manifest/Params. The
    bulky raw dumps -- the complete ``integrated_results.tsv.gz`` (can be hundreds
    of MB), the full ``snp_snp_cooc.tsv`` (SNP+SNP pairs; can be ~300 MB), the
    ``variant_created`` tier, and the ``high_variant_density_regions.bed`` -- are
    INCLUDED ONLY when ``report_full`` is True, and are gzipped when bundled. They
    always remain in the result directory regardless, so nothing is lost; the slim
    default just stays small enough to share/email. (The per-site high-variant-
    density flag + the full raw columns stay available in the result dir.)

    Parameters
    ----------
    result_dir : str, optional
        A CRISPRme result folder. The TSV, .Params.txt, .version.txt, the acfd
        specificity sidecar and the output ZIP location are all resolved from
        here when given.
    integrated_tsv : str, optional
        An explicit integrated_results TSV (``.tsv`` or ``.tsv.gz``). Required
        when ``result_dir`` has no discoverable TSV.
    out_zip : str, optional
        Output ZIP path. Defaults to ``<result_dir or cwd>/<jobid>_report.zip``.
    samplesid_dir : str, optional
        Directory of samplesID files for the superpopulation plot. Auto-detected
        near the install when omitted; the plot degrades to per-dataset bars if
        unresolved.
    params_override : dict, optional
        Override / supply summary fields when no .Params.txt exists (e.g. the
        synthesized summary for a bare sample TSV).
    top_n : int
        Table / top-N TSV size (default 1000).

    Returns
    -------
    str
        Absolute path to the written ZIP.
    """
    global _DROP_MAF
    _DROP_MAF = bool(drop_maf)
    # reset the assembly-only drop set: it is a module global that
    # build_combined_report() assigns, and this process may have rendered an
    # assembly report first. Restores the default, so complete-search output
    # cannot depend on what ran before it.
    global _DROP_KINDS
    _DROP_KINDS = None
    if integrated_tsv is None:
        if not result_dir:
            raise ValueError("Provide result_dir or integrated_tsv")
        integrated_tsv = resolve_integrated_tsv(result_dir)
        if integrated_tsv is None:
            raise FileNotFoundError(
                f"No *integrated_results.tsv found in {result_dir}"
            )
    integrated_tsv = os.path.abspath(integrated_tsv)
    if not os.path.isfile(integrated_tsv):
        raise FileNotFoundError(integrated_tsv)

    job_id = _job_id_from(result_dir, integrated_tsv)

    if out_zip is None:
        base_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
        out_zip = os.path.join(os.path.abspath(base_dir), f"{job_id}_report.zip")
    out_zip = os.path.abspath(out_zip)

    if samplesid_dir is None:
        samplesid_dir = _default_samplesid_dir(result_dir)

    # ---- load data (all columns as str; resolve by name) -------------------
    compression = "gzip" if integrated_tsv.endswith(".gz") else None
    df = pd.read_csv(
        integrated_tsv,
        sep="\t",
        dtype=str,
        compression=compression,
        na_filter=False,
        low_memory=False,
    )
    cols = _resolve(df.columns, list(_COLS.keys()))
    # the carrier gate's tier of each row (read before any row is dropped: the companion
    # names the rows by their line)
    df, gate = load_carrier_gate(result_dir, integrated_tsv, df)
    # drop annotation curated columns whose source is absent from THIS run (no
    # all-"-" COSMIC/ENCODE/... column implying a screen that was never performed)
    global _PRESENT_ANN_KINDS
    _PRESENT_ANN_KINDS = {k for k in _ANNOTATION_KINDS if k in cols}

    # The "Observed" column is meaningful whenever the run has VARIANT off-targets
    # (it classifies each: reference / named carriers / single-variant "observed" /
    # multi-variant "putative"). Keep it in that case -- including sites-only panels
    # like mega, where a single variant is still guaranteed present in >=1 individual.
    # Drop it only for a reference-only run (no variant off-targets at all).
    global _HAS_VARIANTS
    _var_mask, _ref_mask, _ot_mask = partition_masks(df, cols)
    _HAS_VARIANTS = bool(_var_mask.any())

    # De-duplicate REFERENCE off-target rows (locus-completeness can emit the same
    # variant-independent reference site once per co-located haplotype). Applied to
    # the report's working frame only; the raw integrated_results.tsv.gz bundled in
    # the ZIP is copied from the source file and stays complete.
    df = dedupe_reference_rows(df, cols)

    meta = build_summary_meta(
        result_dir, integrated_tsv, df, cols, params_override=params_override
    )
    # Under --per-sample a named carrier roster is the EXACT cis set; population-level
    # multi-variant rosters are a worst-case union (see the "Observed" cell labelling).
    global _PER_SAMPLE, _UNTIERED
    _PER_SAMPLE = meta.get("search_mode") == "per-sample"
    # but not on the datasets a search resolved without the dict-less tiers
    # (.untiered_datasets), whose rows carry no more than the classic dictionaries give,
    # in either mode: the texts that say otherwise, or what --per-sample gives, qualify it
    # for them (the MAF footnote, the Section-6 caption, the legend; the Search mode and
    # Allele-frequency basis rows read meta), and in a per-sample report of a search none
    # of whose datasets has the tiers (untiered_all) a dense window's greedy alignment
    # reads as in population-level (_greedy_union)
    untiered = meta.get("untiered") or []
    _UNTIERED = _PER_SAMPLE and bool(untiered) and bool(meta.get("untiered_all"))
    global _GREEDY_DENSE
    # (by the version the search recorded, not this install's)
    _GREEDY_DENSE = not _since_2_10(gate, meta.get("version"))
    version = meta.get("version") or _package_version()
    has_crispr_bulge = crispr_bulge_computed(df, cols)

    spec_score = read_specificity_score(result_dir, job_id, meta["guides"])  # CFD-based
    # CRISPR-Bulge-based aggregate specificity (only when the ML scorer ran); shown as a
    # second row in the summary card (process_summaries excludes the -1.0 sentinel).
    spec_score_cb = (
        read_specificity_score(result_dir, job_id, meta["guides"], criterion="CRISPR-Bulge")
        if has_crispr_bulge else None
    )

    fn = _parse_results_filename(integrated_tsv)
    sample_superpop = load_sample_superpop(samplesid_dir, fn.get("datasets", ""))
    sample_dataset = load_sample_dataset(samplesid_dir)  # native per-db provenance (dynamic)

    # The rows the carrier gate ranks after every other one (tier C1, by the alignment each
    # view ranks): the top-1000 tables, the plots of Section 2, the validation panel's
    # thresholds and selection and the risk card are of the others (``ranked``,
    # ``ranked_cb``); the summary matrix, the validation panel's totals, run_manifest.json
    # and the population plot count every row, and the demoted ones have their own table.
    demoted = gate_demoted(df)
    ranked = df[~demoted]
    ranked_cb = df[~gate_demoted(df, "_gate_cb")]
    top_df = select_top(ranked, cols, n=top_n)

    # ---- SECTION 1: summary + matrix ---------------------------------------
    try:
        matrix = build_mmb_matrix(df, cols, meta)
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: matrix unavailable: {exc}\n")
        matrix = None
    try:
        summary_matrix_html = render_summary_and_matrix(meta, spec_score, matrix, spec_score_cb)
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: summary section unavailable: {exc}\n")
        summary_matrix_html = "<p>Summary unavailable.</p>"

    # ---- OFF-TARGET RISK card (prepended to Section 1; replaces the legacy aggregated
    # specificity rows). Calibrated per-scorer expected counts over the <=1-gap off-target
    # sites (on-targets excluded). Degrades to nothing on any failure.
    risk_modal_html = ""
    try:
        import risk_card as _rc
        _mmb = _to_int_series(ranked[cols["mmb"]])
        _bul = _to_int_series(ranked[cols["bulges"]])
        _offt = _mmb > 0                                   # off-targets (exclude perfect)
        # CFD is calibrated on <=1-gap; the Bulges column is the CFD-alignment's gap count.
        # (None when it was not computed: the card then says why it has no score)
        _cfd_sc = (_to_float_series(ranked[cols["cfd"]])[_offt & (_bul <= 1)].dropna().tolist()
                   if cfd_computed(df, cols) else None)
        # CRISPR-Bulge: do NOT reuse the CFD-alignment gap count -- the CB score belongs to
        # the CB alignment, whose <=1-gap domain is encoded by score>=0 (>=2-gap -> -1). Pass
        # all off-target CB values; the card keeps only the in-band (>=0.2) ones.
        _cb_mmb = _to_int_series(ranked_cb[cols["mmb"]])
        _cb_sc = (_to_float_series(ranked_cb[cols["crispr_bulge"]])[_cb_mmb > 0].dropna().tolist()
                  if has_crispr_bulge and "crispr_bulge" in cols else None)
        _nperf = int((_mmb == 0).sum())
        _card_html, risk_modal_html = _rc.render_risk_card(meta, _cfd_sc, _cb_sc, _nperf,
                                                           no_score_note=NO_SCORE_NOTE)
        if _card_html:
            # place the risk card BELOW the run inputs + MM/B matrix (reads more naturally)
            summary_matrix_html = summary_matrix_html + _card_html
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: risk card unavailable: {exc}\n")

    # ---- SECTION 2: scatter panels -----------------------------------------
    try:
        scatter_panels = plot_scatter_panels(
            ranked, cols, n=top_n, include_crispr_bulge=has_crispr_bulge, df_cb=ranked_cb
        )
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: scatter panels unavailable: {exc}\n")
        scatter_panels = [
            ("Graphical report", "Plot unavailable.", _placeholder_uri("Plot unavailable"))
        ]

    # ---- SECTION 3: population plot -----------------------------------------
    try:
        pop_uri = plot_population(df, cols, sample_superpop, sample_dataset)
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: population plot unavailable: {exc}\n")
        pop_uri = _placeholder_uri("Population plot unavailable")

    # ---- SECTION 4: validation panel (hybrid worst-case top-100) ------------
    # Compute the panel + the per-tier subsets FIRST, then write each non-empty
    # tier as a CURATED-column TSV (gzip when > ~2 MB) so the section-4 table can
    # link the exact bundled filenames. We stage the files into ``staging`` and
    # record: panel_top100_name, tier_links (key->filename for the sec-4 links),
    # tier_downloads (label,filename for section 5), and staged_tier_paths.
    staging = tempfile.mkdtemp(prefix="crisprme_report_")
    tsv_gz_name = "integrated_results.tsv.gz"
    top1000_name = "top1000.tsv"
    panel_top100_name = None
    tier_links = {}
    tier_downloads = []
    staged_tier_paths = []

    def _stage_curated(sub_df, base_name):
        """Write ``sub_df`` as a curated TSV under ``staging``; gzip if > ~2 MB.

        Returns the bundled filename (basename), or None on failure. Writes a
        plain .tsv first, then re-packs to .tsv.gz when it exceeds TIER_GZIP_BYTES
        (plain .tsv otherwise, per spec)."""
        plain = os.path.join(staging, base_name)
        try:
            write_curated_tsv(sub_df, cols, has_crispr_bulge, plain, start_rank=1)
        except Exception as exc:  # noqa: BLE001 - never abort on a bundled TSV
            sys.stderr.write(f"generate-report: {base_name} unavailable: {exc}\n")
            return None
        if os.path.getsize(plain) > TIER_GZIP_BYTES:
            gz_name = base_name + ".gz"
            gz = os.path.join(staging, gz_name)
            with open(plain, "rb") as src, gzip.open(gz, "wb") as dst:
                shutil.copyfileobj(src, dst, length=1024 * 1024)
            os.remove(plain)
            staged_tier_paths.append(gz)
            return gz_name
        staged_tier_paths.append(plain)
        return base_name

    perfect_banner = ""
    try:
        vp = build_validation_panel(df, cols, demoted=demoted,
                                    demoted_cb=gate_demoted(df, "_gate_cb"))
        # what the gate's demoted rows are, for the panel's row of them: C1, or, in a search
        # of a sites-only dataset, also C2 below the frequency bound (C2 alone, with no panel)
        if gate and gate.get("frequency_bound"):
            vp["gate_demotes"] = "bound" if gate.get("status") == "bound" else "C1+bound"
        perfect_banner = render_perfect_match_banner(vp)
        panel_top100_df = vp.get("panel_df")

        # panel_top100.tsv (curated) -- always a hard bundle when non-empty.
        # Linked in section 4 (tier_links) and section 5 (panel_download in
        # render_html), so it is NOT added to tier_downloads (avoid duplicate).
        if panel_top100_df is not None and len(panel_top100_df) > 0:
            fname = _stage_curated(panel_top100_df, PANEL_TOP100_NAME)
            if fname:
                panel_top100_name = fname
                tier_links["panel"] = fname

        # per-threshold tiers -- only the non-empty ones
        for tier in vp.get("tiers", []):
            # variant_created is the bulky full-data tier (every variant-origin
            # off-target) -> bundle ONLY with report_full; its count still shows in
            # the panel, just without a download link (its rows stay in the result
            # dir's integrated results; no file of the tier is written there).
            if tier.get("key") == "variant_created" and not report_full:
                continue
            sub = tier["df"]
            if sub is None or len(sub) == 0:
                continue
            fname = _stage_curated(sub, tier["filename"])
            if not fname:
                continue
            tier_links[tier["key"]] = fname
            label = f"{tier['label'].replace('&ge;', '>=').replace('&le;', '<=')} ({len(sub):,})"
            tier_downloads.append((label, fname))

        validation_html = render_validation_panel(
            vp, panel_tsv_name=panel_top100_name, tier_links=tier_links,
            raw_bundled=report_full,
        )
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: validation panel unavailable: {exc}\n")
        validation_html = "<p>Validation panel unavailable.</p>"

    # ---- observed-haplotypes companion (observed_haplotypes.tsv) -------------
    # The best-merge keeps ONE per-cluster representative per off-target site on
    # each score axis; a site reached by several distinct observed genotype
    # combinations (haplotypes) collapses to that single row. This companion lists
    # EVERY distinct observed variant haplotype of EVERY site the report shows, with
    # BOTH scores, carriers, AF, phase, and the scorer's verdict joined in by
    # _enrich_with_scores -- the key per-sample deliverable, so
    # it is bundled in the SLIM report when small (size-gated below: an extreme dense
    # per-sample GW run can emit a ~GB companion, which moves to --report-full so the
    # slim report stays shareable; the full file always stays in the result dir). The
    # merge window (single-linkage site clustering) is the run's Merge param (default
    # 3). Built BEFORE the top-1000 tables because each table's "Observed" cell links
    # to a per-site modal keyed off the returned site_map.
    _oh_params = {}
    if result_dir:
        _oh_params = _read_kv_sidecar(os.path.join(result_dir, ".Params.txt"))
        if not _oh_params:
            _oh_params = _read_kv_sidecar(os.path.join(result_dir, "Params.txt"))
    if params_override:
        _oh_params = {**_oh_params, **params_override}
    try:
        _oh_merge_window = int(_oh_params.get("Merge") or _oh_params.get("merge") or 3)
    except (TypeError, ValueError):
        _oh_merge_window = 3
    # BUILT HERE, used twice: the companion needs the CRISPR-Bulge table's sites in
    # its scope (see build_observed_haplotypes_companion), and the table itself is
    # rendered further down from this same frame. Selecting it twice would risk the
    # two drifting apart, which is exactly how the Observed link of a row and the
    # haplotypes behind it stop agreeing.
    top_crispr_bulge_df = None
    if has_crispr_bulge:
        try:
            top_crispr_bulge_df = select_top_crispr_bulge(ranked_cb, cols, n=top_n)
        except Exception as exc:  # noqa: BLE001 - the CFD table must still render
            sys.stderr.write("generate-report: CRISPR-Bulge top-N unavailable: "
                             "%s\n" % exc)
            top_crispr_bulge_df = None
    _oh_name, observed_haplotypes_rows, observed_haplotypes_site_map = (
        build_observed_haplotypes_companion(
            df, integrated_tsv, result_dir, staging, _oh_merge_window,
            top_df=top_df, report_full=report_full,
            top_df_cb=top_crispr_bulge_df,
        )
    )
    # The full companion was written to the staging dir. Copy it to the result dir
    # UNCONDITIONALLY (like the raw integrated_results.tsv it mirrors) so --report-full
    # and manual access always have the full file, even when the slim bundle drops it.
    _oh_staged_path = (
        os.path.join(staging, _oh_name) if _oh_name else None
    )
    _oh_result_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
    if _oh_staged_path and os.path.isfile(_oh_staged_path) and _oh_result_dir:
        _oh_result_path = os.path.join(_oh_result_dir, _oh_name)
        try:
            if os.path.abspath(_oh_result_path) != os.path.abspath(_oh_staged_path):
                shutil.copyfile(_oh_staged_path, _oh_result_path)
        except OSError as exc:  # noqa: BLE001 - never abort the report on this copy
            sys.stderr.write(
                f"generate-report: could not persist observed_haplotypes.tsv to "
                f"the result dir ({exc})\n"
            )
    # SIZE GATE for the slim bundle: on a normal run the companion is tiny and ships
    # in the slim report; on an extreme dense per-sample GW search it can reach ~GB.
    # Mirror the bulky-file gating -- bundle it in the SLIM report only when its size
    # is <= the threshold (CRISPRME_OH_SLIM_MAX_MB, default ~25 MB); otherwise bundle
    # it ONLY under --report-full. The full TSV stays in the result dir regardless.
    # CRITICAL: the inline per-site modals (top-1000, BOTH scorers) are built the same
    # way either way -- only the top-level download link / callout / note and the
    # modal's download button degrade when the companion is NOT in the slim bundle.
    _oh_size = (
        os.path.getsize(_oh_staged_path)
        if (_oh_staged_path and os.path.isfile(_oh_staged_path)) else 0
    )
    _oh_in_slim = bool(_oh_name) and (report_full or _oh_size <= _oh_slim_max_bytes())
    # Name that drives the top-level download link / callout / note AND the modal's
    # download button -- None when the companion is not in this bundle, so all of those
    # degrade gracefully (each is guarded by `if observed_haplotypes_bundle_name:`).
    observed_haplotypes_bundle_name = _oh_name if _oh_in_slim else None
    # Short note shown IN PLACE of the modal download button when the companion is
    # gated out of the slim bundle (the per-site haplotype table stays intact).
    observed_haplotypes_omitted_note = ""
    if _oh_name and not _oh_in_slim:
        observed_haplotypes_omitted_note = (
            "Full observed-haplotypes companion "
            "(<code>observed_haplotypes.tsv</code>) omitted from this slim report "
            "(size &gt; limit); re-run with <code>--report-full</code>, or with Include the "
            "full report on the web form, or read it from the result directory."
        )
    # Per-site modals accumulate here (side effect of build_table_html), shared across
    # the CFD + CRISPR-Bulge tables so a site shown in both emits ONE modal.
    oh_modals = {}

    # ---- SECTION 6: top-1000 table (curated columns incl. annotations) ------
    try:
        table_html = build_table_html(
            top_df, cols, has_crispr_bulge, datasets=meta.get("datasets", ""),
            site_map=observed_haplotypes_site_map, oh_modals=oh_modals,
            oh_download_name=observed_haplotypes_bundle_name,
            oh_omitted_note=observed_haplotypes_omitted_note,
            reference_only=meta.get("reference_only", False), untiered=untiered,
            several=len(meta.get("vcf_names") or []) > 1,
        )
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"generate-report: table unavailable: {exc}\n")
        table_html = "<p>Top-1000 table unavailable.</p>"
    # Second top-1000 table ranked by CRISPR-Bulge (only when CRISPR-Bulge was computed), with
    # a bundled curated TSV alongside top1000.tsv.
    table_crispr_bulge_html = ""
    if has_crispr_bulge and top_crispr_bulge_df is not None:
        try:
            # every column of this table is now its OWN alignment's, not the CFD one's
            cols_cb = cb_axis_cols(top_crispr_bulge_df, cols)
            if len(top_crispr_bulge_df):
                table_crispr_bulge_html = build_table_html(
                    top_crispr_bulge_df, cols_cb, has_crispr_bulge, datasets=meta.get("datasets", ""),
                    gate_prefix="_gate_cb",
                    site_map=observed_haplotypes_site_map, oh_modals=oh_modals,
                    oh_download_name=observed_haplotypes_bundle_name,
                    oh_omitted_note=observed_haplotypes_omitted_note,
                    reference_only=meta.get("reference_only", False), untiered=untiered,
                    several=len(meta.get("vcf_names") or []) > 1,
                )
                # (the CRISPR-Bulge top-1000 is surfaced in the Section-5 top-1000 row next
                # to the CFD one by render_html, not appended to the per-tier list here.)
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"generate-report: CRISPR-Bulge table unavailable: {exc}\n")
            table_crispr_bulge_html, top_crispr_bulge_df = "", None

    # ---- the rows the carrier gate ranks after every other one (tier C1): a table of
    # their own after the top-1000, and all of them in a curated download ---------------
    unobserved_html = ""
    unobserved_name = None
    gate_companion_name = None
    if gate and gate.get("used"):
        try:
            _unobs = df[demoted]
            if "cfd" in cols:
                _unobs = _unobs.assign(
                    _cfd=pd.to_numeric(_unobs[cols["cfd"]], errors="coerce").fillna(-1.0)
                ).sort_values("_cfd", ascending=False, kind="stable").drop(columns=["_cfd"])
            _n_cb_only = int((gate_demoted(df, "_gate_cb") & ~demoted).sum())
            if len(_unobs):
                unobserved_name = _stage_curated(_unobs, UNOBSERVED_NAME)
            _shown = _unobs.head(top_n)
            unobserved_html = render_unobserved_section(
                gate, len(_unobs), _n_cb_only,
                build_table_html(_shown, cols, has_crispr_bulge,
                                 datasets=meta.get("datasets", ""), untiered=untiered)
                if len(_shown) else "",
                unobserved_name, len(_shown),
                int((_to_int_series(_unobs[cols["mmb"]]) == 0).sum()) if "mmb" in cols else 0)
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"generate-report: carrier gate table unavailable: {exc}\n")
            unobserved_html, unobserved_name = "", None
        # the gate's own table (every alignment's tier), the heavy full-data layer
        if report_full:
            try:
                _src = os.path.join(result_dir or os.path.dirname(integrated_tsv),
                                    os.path.basename(gate["companion"]))
                gate_companion_name = "carrier_gate.tsv.gz"
                with open(_src, "rb") as _s, \
                        gzip.open(os.path.join(staging, gate_companion_name), "wb") as _d:
                    shutil.copyfileobj(_s, _d, length=1024 * 1024)
            except (OSError, KeyError) as exc:
                sys.stderr.write(f"generate-report: carrier gate companion not bundled: {exc}\n")
                gate_companion_name = None

    # ---- high-variant-density ("highly complex") regions BED (#144) ----------
    # Merge the per-chromosome beds the search wrote into ONE bundled file (single
    # header) so report readers can see + dig into every dense window where a greedy
    # worst-case alignment is reported and additional alignments may exist. Computed
    # BEFORE render_html so the downloads section can link it + show the count.
    hvdr_bundle_name = None
    hvdr_n_regions = 0
    try:
        import bisect

        _hvdr_src_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
        _hvdr_files = sorted(
            glob.glob(os.path.join(_hvdr_src_dir, "*high_variant_density_regions.bed"))
        )
        # Scope the report's HVDR list to the TOP-N reported off-targets. Genome-wide,
        # a permissive search flags tens of thousands of dense windows, most of them
        # low-relevance -- so keep only regions overlapping a top-N site here; the FULL
        # per-site flag stays in the High_variant_density_region column of the
        # integrated results. Fall back to the full list if positions can't be read.
        _top_pos = {}
        try:
            if "chrom" in cols and "pos" in cols and len(top_df):
                _cs = top_df[cols["chrom"]].astype(str).tolist()
                _ps = pd.to_numeric(top_df[cols["pos"]], errors="coerce").tolist()
                for _c, _p in zip(_cs, _ps):
                    if pd.notna(_p):
                        _top_pos.setdefault(_c, []).append(int(_p))
                for _c in _top_pos:
                    _top_pos[_c].sort()
        except Exception:  # noqa: BLE001
            _top_pos = {}
        _filter_hvdr = bool(_top_pos)
        _TOL = 25  # guide+PAM slack for matching a site to its dense window

        def _hits_top(chrom, start, end):
            arr = _top_pos.get(chrom)
            if not arr:
                return False
            i = bisect.bisect_left(arr, start - _TOL)
            return i < len(arr) and arr[i] <= end + _TOL

        if _hvdr_files:
            _hvdr_path = os.path.join(staging, "high_variant_density_regions.bed")
            _hvdr_seen = set()  # dedup: per-chrom beds carry duplicate region rows
            # the beds' own header: 2.10.0 added the window's bits and four-allele positions
            _hvdr_header = (
                "#chrom\tstart\tend\tguide\tn_variants\t"
                "samples_with_alt\tiupac_protospacer\n"
            )
            with open(_hvdr_files[0]) as _first:
                _top = _first.readline()
                if _top.startswith("#chrom"):
                    _hvdr_header = _top if _top.endswith("\n") else _top + "\n"
            with open(_hvdr_path, "w") as _out:
                _out.write(_hvdr_header)
                for _bf in _hvdr_files:
                    for _ln in open(_bf):
                        if _ln.startswith("#") or not _ln.strip():
                            continue
                        if _filter_hvdr:
                            _p = _ln.split("\t")
                            try:
                                if not _hits_top(_p[0], int(_p[1]), int(_p[2])):
                                    continue
                            except (IndexError, ValueError):
                                continue
                        # count + write each unique region ONCE (the per-chrom writer
                        # emits a row per flagged window per alignment/pass, so the
                        # same window recurs; key on the full normalized row).
                        _key = _ln.rstrip("\n")
                        if _key in _hvdr_seen:
                            continue
                        _hvdr_seen.add(_key)
                        _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                        hvdr_n_regions += 1
            if hvdr_n_regions and report_full:
                # bulky full-data layer only: gzip (the raw .bed can be ~10+ MB)
                _hvdr_gz = _hvdr_path + ".gz"
                with open(_hvdr_path, "rb") as _s, gzip.open(_hvdr_gz, "wb") as _d:
                    shutil.copyfileobj(_s, _d, length=1024 * 1024)
                os.remove(_hvdr_path)
                hvdr_bundle_name = "high_variant_density_regions.bed.gz"
            else:
                os.remove(_hvdr_path)
    except Exception as exc:  # noqa: BLE001 - never abort on the sidecar bundle
        sys.stderr.write(f"generate-report: HVDR bed bundle unavailable: {exc}\n")
        hvdr_bundle_name = None

    # ---- the sites-only density guard's regions (sites_only_guard.py) --------
    # every chromosome's BED merged into one bundled file (small: one line per region)
    guard = None
    guard_bundle_name = None
    try:
        guard = load_density_guard(result_dir or os.path.dirname(integrated_tsv))
        if guard and guard["lines"]:
            with open(os.path.join(staging, GUARD_BUNDLE), "w") as _g:
                _g.write("## CRISPRme sites-only density guard: the regions of the candidates "
                         f"withheld (windows of 2^{guard['bits']} sequences or more)\n")
                _g.write("#chrom\tstart\tend\tguide\tcandidates_withheld\tmax_bits\n")
                _g.writelines(guard["lines"])
            guard_bundle_name = GUARD_BUNDLE
    except Exception as exc:  # noqa: BLE001 - never abort on the sidecar bundle
        sys.stderr.write(f"generate-report: sites-only density guard BED unavailable: {exc}\n")
        guard_bundle_name = None

    # ---- SNP+indel cis co-occurrence companion (*.indel_snp_cooc.tsv) --------
    # The indel post-analysis writes ONE 12-column *.indel_snp_cooc.tsv per
    # chromosome (header at analisi_indels_NNN.py); nothing merges them, so the
    # flagship SNP+indel cis co-occurrence output is otherwise invisible in the
    # report. Concat them here into a single bundled file (keep the FIRST header
    # only) and count the CONFIRMED-cis rows (phase field contains "cis") so the
    # Downloads section can link the file + show the count. Mirrors the HVDR merge
    # above; never aborts the report on a malformed sidecar.
    cooc_bundle_name = None
    cooc_n_rows = 0
    cooc_n_cis = 0
    try:
        _cooc_src_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
        _cooc_files = sorted(
            glob.glob(os.path.join(_cooc_src_dir, "*indel_snp_cooc.tsv"))
        )
        if _cooc_files:
            _cooc_path = os.path.join(staging, "indel_snp_cooc.tsv")
            _cooc_header_written = False
            _cooc_seen = set()  # dedup: the writer emits a cooc row per alignment
            #                     pass for the same off-target (~10x duplication on
            #                     real data), so count + bundle each UNIQUE row once.
            with open(_cooc_path, "w") as _out:
                for _cf in _cooc_files:
                    with open(_cf) as _src:
                        for _i, _ln in enumerate(_src):
                            if _i == 0:  # each per-chrom file has its own header
                                if not _cooc_header_written:
                                    _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                                    _cooc_header_written = True
                                continue
                            if not _ln.strip():
                                continue
                            _key = _ln.rstrip("\n")
                            if _key in _cooc_seen:
                                continue
                            _cooc_seen.add(_key)
                            _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                            cooc_n_rows += 1
                            # phase (col index 8, 0-based) is CONFIRMED or PUTATIVE
                            # -- EVERY row is already a cis co-occurrence; CONFIRMED
                            # means the same-haplotype phasing is proven (all carriers
                            # phased). Count the CONFIRMED subset (indel_snp_cis.py).
                            _parts = _key.split("\t")
                            if len(_parts) > 8 and _parts[8].strip().upper() == "CONFIRMED":
                                cooc_n_cis += 1
            if cooc_n_rows:
                cooc_bundle_name = "indel_snp_cooc.tsv"
            else:
                os.remove(_cooc_path)
    except Exception as exc:  # noqa: BLE001 - never abort on the sidecar bundle
        sys.stderr.write(f"generate-report: indel_snp_cooc bundle unavailable: {exc}\n")
        cooc_bundle_name = None

    # ---- SNP+SNP co-occurrence companion (*.snp_snp_cooc.tsv) ----------------
    # The SNP post-analysis writes ONE *.snp_snp_cooc.tsv per chromosome (one row
    # per off-target that USES >=2 co-occurring SNP alts; header at
    # snp_snp_cooc_companion.py). Nothing merges them, so -- exactly like the
    # SNP+indel cooc above -- concat here (keep the FIRST header), dedup, and count
    # the CONFIRMED-phase rows (Phase is col index 7). Distinct glob from
    # *indel_snp_cooc.tsv (the two suffixes never cross-match). Never aborts.
    snp_snp_bundle_name = None
    snp_snp_n_rows = 0
    snp_snp_n_confirmed = 0
    try:
        _ss_src_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
        _ss_files = sorted(glob.glob(os.path.join(_ss_src_dir, "*snp_snp_cooc.tsv")))
        if _ss_files:
            _ss_path = os.path.join(staging, "snp_snp_cooc.tsv")
            _ss_header_written = False
            _ss_seen = set()
            with open(_ss_path, "w") as _out:
                for _sf in _ss_files:
                    with open(_sf) as _src:
                        for _ln in _src:
                            if _ln.startswith("#"):  # comment banner + header
                                if not _ss_header_written and _ln.startswith("#Chromosome"):
                                    _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                                    _ss_header_written = True
                                continue
                            if not _ln.strip():
                                continue
                            _key = _ln.rstrip("\n")
                            if _key in _ss_seen:
                                continue
                            _ss_seen.add(_key)
                            _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                            snp_snp_n_rows += 1
                            _parts = _key.split("\t")
                            if len(_parts) > 7 and _parts[7].strip().upper() == "CONFIRMED":
                                snp_snp_n_confirmed += 1
            if snp_snp_n_rows and report_full:
                # bulky full-data layer only: gzip (the raw TSV can be ~300 MB)
                _ss_gz = _ss_path + ".gz"
                with open(_ss_path, "rb") as _s, gzip.open(_ss_gz, "wb") as _d:
                    shutil.copyfileobj(_s, _d, length=1024 * 1024)
                os.remove(_ss_path)
                snp_snp_bundle_name = "snp_snp_cooc.tsv.gz"
            else:
                os.remove(_ss_path)
    except Exception as exc:  # noqa: BLE001 - never abort on the sidecar bundle
        sys.stderr.write(f"generate-report: snp_snp_cooc bundle unavailable: {exc}\n")
        snp_snp_bundle_name = None

    # ---- per-dataset INDEL allele-frequency companion (*.indel_af.tsv) ---------
    # The mega sites-only panel supplies indel AF via the build_mega_indel_af.py
    # sidecar; the SNP-only Tier-0 registry cannot hold indels, so the indel post-
    # analysis writes ONE *.indel_af.tsv per chromosome (chrom / offtarget_start /
    # indel pos+ref+alt / per-dataset AF_<label> / AF_max -- header at
    # analisi_indels_NNN.py). Nothing merges them, so the indel per-dataset AF is
    # otherwise invisible in the report. Concat here (first header only), dedup exact
    # duplicate rows (the emitter writes one per alignment pass), count, and bundle so
    # Downloads can link it. Mirrors the cooc merge above; never aborts the report.
    indel_af_bundle_name = None
    indel_af_n_rows = 0
    try:
        _iaf_src_dir = result_dir if result_dir else os.path.dirname(integrated_tsv)
        _iaf_files = sorted(glob.glob(os.path.join(_iaf_src_dir, "*indel_af.tsv")))
        if _iaf_files:
            _iaf_path = os.path.join(staging, "indel_af.tsv")
            _iaf_header_written = False
            _iaf_seen = set()
            with open(_iaf_path, "w") as _out:
                for _f in _iaf_files:
                    with open(_f) as _src:
                        for _i, _ln in enumerate(_src):
                            if _i == 0:  # each per-chrom file has its own header
                                if not _iaf_header_written:
                                    _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                                    _iaf_header_written = True
                                continue
                            if not _ln.strip():
                                continue
                            _key = _ln.rstrip("\n")
                            if _key in _iaf_seen:
                                continue
                            _iaf_seen.add(_key)
                            _out.write(_ln if _ln.endswith("\n") else _ln + "\n")
                            indel_af_n_rows += 1
            if indel_af_n_rows:
                indel_af_bundle_name = "indel_af.tsv"
            else:
                os.remove(_iaf_path)
    except Exception as exc:  # noqa: BLE001 - never abort on the sidecar bundle
        sys.stderr.write(f"generate-report: indel_af bundle unavailable: {exc}\n")
        indel_af_bundle_name = None

    # ---- FOOTER (unnumbered; section 7 is the annotation legend, built in
    #      render_html via build_annotation_legend_html) -----------------------
    footer_html = build_footer(meta, version, os.path.basename(integrated_tsv))

    # inputs/criteria box built HERE (after tiers staged) so the variant_created
    # link uses the ACTUAL bundled filename (.tsv or .tsv.gz), never a broken guess.
    # per-dataset panel sizes for the 'Variants included' row (reuse the already
    # loaded native-provenance map; cheap -- just tallies sample IDs): of the samples the
    # search ran with (run_sample_ids), each under its own dataset. Every list in
    # samplesIDs/ was counted, other datasets' and the lists Settings writes too (M2).
    _run_ids = run_sample_ids(result_dir)
    _ds_counts = {}
    for _sid, _lbl in sample_dataset.items():
        if _run_ids is None or _sid in _run_ids:
            _ds_counts[_lbl] = _ds_counts.get(_lbl, 0) + 1
    _reg_vc = _registry_variant_count(result_dir, meta)
    inputs_criteria_html = render_inputs_criteria(
        meta, tier_links.get("variant_created"),
        dataset_counts=_ds_counts,
        variant_count=_reg_vc,
        no_registry=_run_lacks_registry(result_dir, meta),
        n_variant=vp.get("n_variant"),
        gate_row=render_gate_row(gate),
        guard_row=render_guard_row(guard, guard_bundle_name, gate,
                                   meta.get("sites_only_guard")),
    )
    # Assemble the per-site observed-haplotype modals (built as a side effect of the
    # top-1000 table renders) into a single backdrop + modal set + one self-contained
    # toggle script. The script is the ONLY <script> in report.html: no external
    # resources, no network, no eval -- it just shows/hides divs on click/Escape.
    observed_haplotypes_modals_html = build_observed_haplotypes_modals_html(oh_modals)
    # append the risk-card "How to read this" modal (a CSS-only :target modal -- no
    # script, so the report stays self-contained)
    if risk_modal_html:
        observed_haplotypes_modals_html += risk_modal_html
    # the Section-2 plots and the Section-6 tables leave out the sites with mm+b <= 1:
    # say so under each, and where they are
    # NAMES ONLY THE CFD TABLE. The counts and the locator sentence below are computed
    # on the CFD axis (cols["mmb"]), and the panel and the mm+b<=1 tier file are too.
    # The CRISPR-Bulge table excludes on ITS OWN axis, so a row whose CFD alignment
    # needs 3 edits and whose CB alignment needs 1 is absent from that table and from
    # these counts alike: a note claiming to speak for both would be wrong about it.
    # The CRISPR-Bulge table states its own rule in its caption. The note is rendered
    # UNDER the "Ranked by CFD score" heading, not above both, so "this table" has a
    # referent on the page as well as in this string.
    _shown_tables = f"this table or its download (<code>{_esc(top1000_name)}</code>)"
    plots_exclusion_note = top_exclusion_note(
        ranked, cols, "these plots", panel_top100_name, mmb_le_1_name=tier_links.get("mmb_1")
    )
    table_exclusion_note = top_exclusion_note(
        ranked, cols, _shown_tables, panel_top100_name, mmb_le_1_name=tier_links.get("mmb_1")
    )
    # where a --per-sample search can still report a dense window by its greedy worst-case
    # alignment (the legend's High_complexity_region entry, the --report-full callout)
    dense_greedy = _dense_greedy_clauses(df, cols, untiered)
    # BUILT BEFORE THE HTML. The page says "bundled here"; if that sentence is written
    # before the file is made, a failed bundle leaves the report asserting a file the
    # ZIP does not hold. So it is produced first and its NAME is threaded in -- the
    # same shape the observed-haplotypes companion already uses.
    _scoped_scores_path = _bundle_scoped_haplotype_scores(
        staging, result_dir, _staged_targets_for_scores(staging, top_df, cols,
                                                        has_crispr_bulge,
                                                        top_df_cb=top_crispr_bulge_df))
    # ONE FILE, NOT TWO. The scored companion is built for its verdicts and then
    # FOLDED INTO the observed-haplotypes companion rather than bundled beside it:
    # both were one row per site x haplotype over the same top-ranked sites, and two
    # files of the same rows under different names is how a reader ends up comparing
    # a number with itself. The whole-RUN scored file still goes beside the results;
    # that one covers the genome, where this covers what the report shows.
    _n_scored = _enrich_with_scores(observed_haplotypes_rows, _scoped_scores_path)
    if _n_scored and _oh_staged_path and os.path.isfile(_oh_staged_path):
        try:
            import observed_haplotypes_companion as _oh_writer
            _oh_writer.write_companion(_oh_staged_path, observed_haplotypes_rows)
            if _oh_result_dir:
                _p = os.path.join(_oh_result_dir, _oh_name)
                if os.path.abspath(_p) != os.path.abspath(_oh_staged_path):
                    shutil.copyfile(_oh_staged_path, _p)
        except Exception as exc:  # noqa: BLE001 - the un-enriched file still stands
            sys.stderr.write("generate-report: observed haplotypes kept without the "
                             "scored columns: %s\n" % exc)
    if _scoped_scores_path:
        try:
            os.remove(_scoped_scores_path)   # folded in; never bundled separately
        except OSError:
            pass

    html_doc = render_html(
        job_id, summary_matrix_html, scatter_panels, pop_uri, validation_html,
        table_html, (tsv_gz_name if report_full else None), top1000_name, footer_html,
        panel_top100_name=panel_top100_name,
        tier_downloads=tier_downloads,
        hvdr_bundle_name=hvdr_bundle_name,
        hvdr_n_regions=hvdr_n_regions,
        cooc_bundle_name=cooc_bundle_name,
        cooc_n_rows=cooc_n_rows,
        cooc_n_cis=cooc_n_cis,
        snp_snp_bundle_name=snp_snp_bundle_name,
        snp_snp_n_rows=snp_snp_n_rows,
        snp_snp_n_confirmed=snp_snp_n_confirmed,
        indel_af_bundle_name=indel_af_bundle_name,
        indel_af_n_rows=indel_af_n_rows,
        observed_haplotypes_bundle_name=observed_haplotypes_bundle_name,
        observed_haplotypes_modals=observed_haplotypes_modals_html,
        perfect_banner=perfect_banner,
        next_steps_html=render_next_steps_box(vp),
        table_crispr_bulge_html=table_crispr_bulge_html,
        inputs_criteria_html=inputs_criteria_html,
        plots_exclusion_note=plots_exclusion_note,
        table_exclusion_note=table_exclusion_note,
        untiered=untiered,
        n_variant=vp.get("n_variant"),
        unobserved_html=unobserved_html,
        unobserved_name=unobserved_name,
        gate_companion_name=gate_companion_name,
        dense_greedy=dense_greedy,
        legend_html=(
            '<h3 style="margin:0.6em 0 0.3em">Scores &amp; columns</h3>'
            + build_score_legend_html(untiered, gate=gate)
            + (
                '<h3 style="margin:1.2em 0 0.3em">Annotations</h3>' + _ann_legend
                if (_ann_legend := build_annotation_legend_html(
                    cols, df, hvdr_how=_hvdr_how(
                        _hvdr_where(hvdr_bundle_name, hvdr_n_regions, report_full),
                        dense_greedy)))
                else ""
            )
        ),
    )

    # make every inline <code>FILE</code> reference to a bundled download clickable
    # (only files ACTUALLY bundled -> a slim report never links the full-data files)
    _linkable = {top1000_name}
    if report_full:
        _linkable.add(tsv_gz_name)
    if panel_top100_name:
        _linkable.add(panel_top100_name)
    if hvdr_bundle_name:
        _linkable.add(hvdr_bundle_name)
    if guard_bundle_name:
        _linkable.add(guard_bundle_name)
    if cooc_bundle_name:
        _linkable.add(cooc_bundle_name)
    if observed_haplotypes_bundle_name:
        _linkable.add(observed_haplotypes_bundle_name)
    if top_crispr_bulge_df is not None and len(top_crispr_bulge_df):
        _linkable.add("top1000_crispr_bulge.tsv")
    if unobserved_name:
        _linkable.add(unobserved_name)
    if gate_companion_name:
        _linkable.add(gate_companion_name)
    _linkable.update(v for v in tier_links.values() if v)
    html_doc = _linkify_bundled_filenames(html_doc, _linkable)

    # ---- stage the remaining files and zip -j (flat) -----------------------
    try:
        html_path = os.path.join(staging, "report.html")
        with open(html_path, "w", encoding="utf-8") as handle:
            handle.write(html_doc)

        # top1000.tsv -- curated columns (same schema as the table + downloads)
        top1000_path = os.path.join(staging, top1000_name)
        try:
            write_top1000_tsv(top_df, cols, has_crispr_bulge, top1000_path)
        except Exception as exc:  # noqa: BLE001 - never abort on the bundled TSV
            sys.stderr.write(f"generate-report: top1000.tsv unavailable: {exc}\n")
            with open(top1000_path, "w") as handle:
                handle.write("\t".join(curated_headers(has_crispr_bulge)) + "\n")

        # top1000_crispr_bulge.tsv -- the CRISPR-Bulge-ranked companion (same curated schema)
        if top_crispr_bulge_df is not None and len(top_crispr_bulge_df):
            try:
                write_top1000_tsv(
                    top_crispr_bulge_df, cb_axis_cols(top_crispr_bulge_df, cols),
                    has_crispr_bulge,
                    os.path.join(staging, "top1000_crispr_bulge.tsv"),
                    gate_prefix="_gate_cb",
                )
            except Exception as exc:  # noqa: BLE001 - never abort on the bundled TSV
                sys.stderr.write(f"generate-report: top1000_crispr_bulge.tsv unavailable: {exc}\n")

        # The complete RAW results (all 85 columns) are the heavy full-data layer
        # (the gzip can be hundreds of MB) -> bundle ONLY with report_full; the raw
        # dump always stays in the result dir regardless, so nothing is lost. Also
        # skips the wasteful re-gzip of a multi-GB dump on the slim default.
        bundle = [html_path, top1000_path]
        if report_full:
            gz_path = os.path.join(staging, tsv_gz_name)
            if integrated_tsv.endswith(".gz"):
                shutil.copyfile(integrated_tsv, gz_path)
            else:
                with open(integrated_tsv, "rb") as src, gzip.open(gz_path, "wb") as dst:
                    shutil.copyfileobj(src, dst, length=1024 * 1024)
            bundle.insert(1, gz_path)
        _crispr_bulge_path = os.path.join(staging, "top1000_crispr_bulge.tsv")
        if os.path.isfile(_crispr_bulge_path):
            bundle.append(_crispr_bulge_path)
        # THE SCORER'S VERDICT, WITHOUT A SECOND FILE. A reader of the report needs to
        # know whether any haplotype of a top-1000 site is above the operating point.
        # Until 2.10.2 that meant bundling a top1000-scoped copy of haplotype_scores
        # beside this one; since 2.10.2 the scoped copy is built, JOINED into
        # observed_haplotypes (_enrich_with_scores) and then removed, so the report
        # carries one file instead of two. The unscoped run-wide file -- 627 MB against
        # a 4.4 MB report -- stays beside the results, never bundled.

        bundle += staged_tier_paths
        if hvdr_bundle_name:
            bundle.append(os.path.join(staging, hvdr_bundle_name))
        if guard_bundle_name:
            bundle.append(os.path.join(staging, guard_bundle_name))
        if gate_companion_name:
            bundle.append(os.path.join(staging, gate_companion_name))
        if cooc_bundle_name:
            bundle.append(os.path.join(staging, cooc_bundle_name))
        if snp_snp_bundle_name:
            bundle.append(os.path.join(staging, snp_snp_bundle_name))
        if indel_af_bundle_name:
            # pre-existing gap (#184): the indel_af.tsv companion was staged, counted
            # and linked but never added to the ZIP -> a broken download link. Bundle it.
            bundle.append(os.path.join(staging, indel_af_bundle_name))
        if observed_haplotypes_bundle_name:
            # the per-sample observed-haplotypes companion is a SLIM-report deliverable,
            # bundled when non-empty AND <= the slim size gate (or under --report-full);
            # the size gate set observed_haplotypes_bundle_name to None otherwise, so an
            # over-limit companion is NOT bundled here (it stays in the result dir, and
            # the inline per-site modals render regardless -- see the gate above).
            bundle.append(os.path.join(staging, observed_haplotypes_bundle_name))

        # machine-readable run manifest (IND traceability) + the raw .Params.txt, so
        # the ZIP is self-sufficient for re-execution. Never break the report on it.
        try:
            _manifest = {
                # never a hardcoded release number: this manifest is the IND
                # traceability record, so stamping a plausible-but-wrong version is
                # worse than admitting the run did not record one.
                "crisprme_version": meta.get("version") or _package_version() or "unknown",
                "report_generator": "v" + (meta.get("version") or _package_version() or "unknown"),
                "generated_date": meta.get("date"),
                "guides": meta.get("guides"),
                "nuclease": meta.get("nuclease"),
                "pam": meta.get("pam"),
                "genome": meta.get("genome"),
                # null for a reference-only search: it searched no variant dataset
                "variant_datasets": (
                    None if meta.get("reference_only") else meta.get("datasets")),
                "search": {
                    "mismatches": meta.get("mm"),
                    "bulges_dna": meta.get("bdna"),
                    "bulges_rna": meta.get("brna"),
                    "max_total_edits": meta.get("max_edits"),
                    "observed_max_mismatches_plus_bulges": meta.get("obs_max_mmb"),
                },
                "counts": {
                    "total_sites": meta.get("n_total"),
                    "off_targets": meta.get("n_offtarget"),
                    "on_target_perfect_matches": (
                        vp.get("n_perfect_total") if isinstance(vp, dict) else None),
                    "variant_created_off_targets": (
                        vp.get("n_variant") if isinstance(vp, dict) else None),
                    "recommended_panel_size": (
                        vp.get("panel_size") if isinstance(vp, dict) else None),
                },
                "database": _reg_vc,  # {n_records SNPs, n_indels, databases} or None
                # the carrier gate: how it ran, and its tiers by each row's highest-CFD
                # alignment (None for a search that wrote no sidecar)
                "carrier_gate": ({
                    "status": gate.get("status"),
                    "used": gate.get("used"),
                    "panels": [p.get("name") for p in gate.get("panels") or []],
                    "min_expected": gate.get("min_expected"),
                    # the tiers by each row's highest-CFD alignment, A_same_score, the A
                    # rows a haplotype reaches the row's CFD on without every variant, and
                    # C2_below_bound, the C2 rows of a sites-only search below the frequency
                    # bound, ranked after the others (D6)
                    "tiers": gate.get("counts"),
                    "frequency_bound": bool(gate.get("frequency_bound")),
                } if gate else None),
                "source_integrated_results": os.path.basename(integrated_tsv),
                # Resolved from the engine on PATH, never hardcoded: the literal
                # "v2.8.3" here outlived three CRISPRitz pins and shipped a wrong
                # engine version in every report manifest.
                "crispritz_version": _crispritz_version(),
                "crispritz_note": (
                    "search-engine (CRISPRitz) version is resolved from the engine on "
                    "PATH; null when it could not be determined. See Params.txt for "
                    "the exact run parameters."
                ),
            }
            # WHICH ALIGNMENT EACH CURATED DOWNLOAD IS. The two top-1000 TSVs share a
            # header but not an axis, and a reader joining them offline on
            # (Chromosome, Position) gets two mismatch counts and two variant sets for
            # one site with nothing in either file to say why. A `#` line cannot carry
            # it: extract-flanks reads these tables by raw row index (that index IS its
            # join key) and does not skip comments, so a comment block would misjoin
            # every row. The manifest is the one place in the bundle that can say it
            # without touching a byte a consumer parses.
            _manifest["downloads"] = {
                "top1000.tsv": {
                    "ranked_by": "CFD",
                    "alignment": "highest_CFD",
                    "note": "Alignment, Mismatches, Bulges, REF/ALT_origin, Variant, "
                            "MAF and Observed are the highest-CFD alignment's. The "
                            "CRISPR-Bulge column is the site's CRISPR-Bulge alignment's "
                            "score: the integrator writes no CRISPR-Bulge score on the "
                            "CFD projection.",
                },
                "top1000_crispr_bulge.tsv": {
                    "ranked_by": "CRISPR-Bulge",
                    "alignment": "highest_CRISPR_BULGE",
                    "note": "Alignment, Mismatches, Bulges, REF/ALT_origin, Variant, "
                            "MAF and Observed are the highest-CRISPR-Bulge alignment's. "
                            "The CFD column is the site's CFD alignment's score -- there "
                            "is no CFD on this projection -- so on a site the two "
                            "aligners resolve differently a row can read "
                            "REF/ALT_origin=REF with a CFD that a variant allele "
                            "produced. Compare CFD against CFD_ref to see it. Position "
                            "and Strand are the site's identity in both files, so the "
                            "two join on them.",
                },
            }
            _man_path = os.path.join(staging, "run_manifest.json")
            with open(_man_path, "w") as _mf:
                json.dump(_manifest, _mf, indent=2, sort_keys=True)
            bundle.append(_man_path)
            if result_dir:
                for _pn in (".Params.txt", "Params.txt"):
                    _pp = os.path.join(result_dir, _pn)
                    if os.path.isfile(_pp):
                        _dst = os.path.join(staging, "Params.txt")
                        shutil.copyfile(_pp, _dst)
                        bundle.append(_dst)
                        break
                # and the record of the indexes the search took (build_summary_meta)
                _pp = os.path.join(result_dir, INDEXES_SEARCHED_FILE)
                if os.path.isfile(_pp):
                    _dst = os.path.join(staging, INDEXES_SEARCHED_FILE.lstrip("."))
                    shutil.copyfile(_pp, _dst)
                    bundle.append(_dst)
        except Exception as exc:  # noqa: BLE001 - manifest is optional
            sys.stderr.write(f"generate-report: run_manifest unavailable: {exc}\n")

        if os.path.exists(out_zip):
            os.remove(out_zip)
        os.makedirs(os.path.dirname(out_zip), exist_ok=True)
        # Layout: report.html at the TOP level, every other bundled file under
        # data/ -- so unzipping shows a single obvious report.html plus a data/
        # folder. The in-HTML links point at data/<name> (see _dl_href), so the
        # report stays fully self-contained and openable in place.
        import zipfile

        def _arcname(path):
            base = os.path.basename(path)
            return base if base == "report.html" else f"{DATA_SUBDIR}/{base}"

        with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED) as zf:
            for p in bundle:
                zf.write(p, _arcname(p))
    finally:
        shutil.rmtree(staging, ignore_errors=True)

    return out_zip


def _combined_origin_split_figure_uri(summary):
    """Static PNG (base64 data URI) of the paternal/maternal origin split --
    same 3 real counts and colors as the live results page's plotly bar
    (assembly-origin-split-graph), redrawn in matplotlib since this report
    has no <script>. Uses matplotlib.pyplot (already imported + backend
    configured module-level, `matplotlib.use("Agg")` above).

    NOT currently used by build_combined_report() -- superseded 2026-09-09
    by _combined_haplotype_coverage_figure_uri() (this one's per-segment
    labels collided whenever a segment was narrow; the mapped/unmapped
    figure's one-annotation-per-bar approach doesn't have that problem).
    Kept in case the mapped/unmapped split is ever unwanted again."""
    both = summary.get("both", 0)
    pat_only = summary.get("paternal_only", 0)
    mat_only = summary.get("maternal_only", 0)
    if both + pat_only + mat_only == 0:
        return None
    fig, ax = plt.subplots(figsize=(7.2, 1.5))
    left = 0
    for value, color, label in (
        (both, "#2b6cb0", f"Both haplotypes ({both})"),
        (pat_only, "#63b3ed", f"Paternal-only ({pat_only})"),
        (mat_only, "#f6ad55", f"Maternal-only ({mat_only})"),
    ):
        ax.barh([0], [value], left=left, color=color, label=label)
        left += value
    ax.set_yticks([])
    ax.set_xlabel("Reconciled off-target sites")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.55), ncol=3, frameon=False, fontsize=9)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


# Curated view of the reconciled (paternal/maternal-paired) schema -- NOT
# build_curated_frame()/build_table_html() (those are tied to complete-
# search's REF/ALT schema and don't apply to this table's shape), but reuses
# their exact output CSS classes (ottable/ottable-wrap) so it's styled
# identically for free.
_COMBINED_TABLE_COLS = [
    ("Spacer+PAM", "Spacer+PAM"),
    ("hg38_chr", "Chromosome"),
    ("hg38_start", "Start"),
    ("Strand_(fewest_mm+b)", "Strand"),
    ("CFD_score_(fewest_mm+b)_paternal", "CFD (Paternal)"),
    ("CFD_score_(fewest_mm+b)_maternal", "CFD (Maternal)"),
    ("Mismatches_(fewest_mm+b)_paternal", "MM (Paternal)"),
    ("Mismatches_(fewest_mm+b)_maternal", "MM (Maternal)"),
    ("origin", "Origin"),
]


def _combined_curated_top_df(combined_df, top_n=1000):
    """Top-N reconciled sites, sorted by best CFD across either haplotype,
    with display-friendly column names. Shared by the HTML table AND the
    bundled curated TSV download, so both always show the same rows.

    NOT currently used by build_combined_report() -- superseded 2026-09-10
    by a pooled, standard-curated-column Top-1000 (reconciled + paternal-
    private + maternal-private, matching complete-search's own Section 6
    format with a `Site_category` column added) after real feedback that
    "Top 1000" should mean across ALL sites, mappable and not, same as the
    validation panel below it. Kept in case the paternal-vs-maternal
    side-by-side comparison view (this function's real value -- showing
    both haplotypes' independent CFD/MM on one row) is wanted again
    somewhere else."""
    if combined_df.empty:
        return pd.DataFrame(columns=["Rank"] + [label for _, label in _COMBINED_TABLE_COLS])
    df = combined_df.copy()
    # There is no bare "Spacer+PAM" column -- it's always haplotype-suffixed
    # (Spacer+PAM_paternal/_maternal). Same combine_first merge the live
    # results page already does (results_page.py's result_page_assembly):
    # the two are always identical on "both" rows (same guide regardless of
    # haplotype), so fall back to whichever haplotype actually has a value
    # on paternal_only/maternal_only rows.
    if "Spacer+PAM_paternal" in df.columns and "Spacer+PAM_maternal" in df.columns:
        df["Spacer+PAM"] = df["Spacer+PAM_paternal"].combine_first(df["Spacer+PAM_maternal"])
    present_cols = [src for src, _ in _COMBINED_TABLE_COLS if src in df.columns]
    label_cols = [label for label in dict(_COMBINED_TABLE_COLS).values()]
    if not present_cols:
        return pd.DataFrame(columns=["Rank"] + label_cols)
    cfd_cols = [
        c for c in ("CFD_score_(fewest_mm+b)_paternal", "CFD_score_(fewest_mm+b)_maternal")
        if c in df.columns
    ]
    if cfd_cols:
        df["_best_cfd"] = pd.concat(
            [pd.to_numeric(df[c], errors="coerce") for c in cfd_cols], axis=1
        ).max(axis=1)
        df = df.sort_values("_best_cfd", ascending=False)
    df = df.head(top_n)
    out = df[present_cols].rename(columns=dict(_COMBINED_TABLE_COLS)).reset_index(drop=True)
    out.insert(0, "Rank", range(1, len(out) + 1))
    return out


def _combined_ranked_table_html(curated_df):
    """NOT currently used by build_combined_report() -- superseded 2026-09-10,
    see _combined_curated_top_df()'s docstring."""
    if curated_df.empty:
        return "<p>No reconciled off-targets to show.</p>"
    head_html = "".join(f"<th>{_esc(c)}</th>" for c in curated_df.columns)
    rows = [
        "<tr>" + "".join(f"<td>{_esc(v)}</td>" for v in row) + "</tr>"
        for _, row in curated_df.iterrows()
    ]
    return (
        '<div class="ottable-wrap"><table class="ottable">'
        f"<thead><tr>{head_html}</tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table></div>"
    )


def _combined_criteria_html(params, guide=None, specificity=None, coverage=None):
    """Left-column summary card -- the assembly-search analog of
    render_summary_and_matrix()'s own `left_html` (build_report()'s real
    per-haplotype report), same summary-card/summary-table CSS, same row
    shape (gRNA/Nuclease/PAM/Genome/Mismatches/Bulges/Max total
    edits/Specificity Score) -- extended with a SECOND genome row (Paternal
    + Maternal, vs. their one Genome row) and the haplotype-coverage counts
    that have no per-haplotype-report analog at all (2026-09-09, brought to
    Summary-section parity: previously this card and the coverage counts
    were two separate cards side by side, which didn't match the real
    report's one-left-card/one-right-matrix-card shape).

    `guide`, `specificity` ({"paternal":.., "maternal":..}), and `coverage`
    (the same summary dict `reconcile_haplotypes()` returns) are optional
    so this still degrades gracefully if a caller only wants the bare
    parameters (unused today, kept for the earlier callers' compatibility)."""
    rows = []
    if guide is not None:
        rows.append(("gRNA (spacer+PAM)", guide))
    rows += [
        ("Nuclease", params.get("Nuclease", "n/a")),
        ("PAM", params.get("Pam", "n/a")),
        ("Paternal genome", params.get("Genome_paternal", "n/a")),
        ("Maternal genome", params.get("Genome_maternal", "n/a")),
        ("Mismatches", params.get("Mismatches", "n/a")),
    ]
    try:
        _bd, _br = int(params.get("DNA")), int(params.get("RNA"))
        bulge_disp = f"{_bd} / {_br} (up to {_bd + _br} total; a DNA and an RNA bulge may co-occur in one alignment)"
    except (TypeError, ValueError):
        bulge_disp = f"{params.get('DNA', 'n/a')} / {params.get('RNA', 'n/a')}"
    rows.append(("Bulges (DNA / RNA)", bulge_disp))
    rows.append(("Max total edits", params.get("Max_total_edits", "n/a")))
    if specificity:
        rows.append(("Aggregated Specificity Score, Paternal (0-100; higher = more specific)",
                      specificity.get("paternal", "n/a")))
        rows.append(("Aggregated Specificity Score, Maternal (0-100; higher = more specific)",
                      specificity.get("maternal", "n/a")))
    if coverage:
        rows.append(("Found in both haplotypes", coverage.get("both", 0)))
        rows.append(("Paternal-only", coverage.get("paternal_only", 0)))
        rows.append(("Maternal-only", coverage.get("maternal_only", 0)))
        rows.append(("Paternal non-mappable to hg38", coverage.get("paternal_non_mappable", 0)))
        rows.append(("Maternal non-mappable to hg38", coverage.get("maternal_non_mappable", 0)))
    # class="k" matches render_summary_and_matrix()'s real left card exactly
    # (table.summary-table td.k { font-weight:600; background:#f7fafc } in
    # _CSS) -- label bold, value plain. Was backwards (value bold, label
    # plain) before 2026-09-09.
    body = "".join(f'<tr><td class="k">{_esc(k)}</td><td>{_esc(v)}</td></tr>' for k, v in rows)
    return f'<div class="summary-card"><table class="summary-table"><tbody>{body}</tbody></table></div>'


def _encode_png_file(path):
    """Base64 data URI for an arbitrary on-disk PNG, or None if missing --
    same tiny read-and-encode results_page.py's own `_encode_png` already
    uses for these exact files, duplicated rather than cross-imported since
    this module (generate_report.py) is also used standalone from the CLI,
    without the web stack results_page.py depends on."""
    try:
        with open(path, "rb") as fh:
            return "data:image/png;base64," + base64.b64encode(fh.read()).decode()
    except OSError:
        return None


def _combined_ranked_score_images_html(hap_dirs, hap_output_names, guide):
    """Paternal | Maternal, side by side, for each of CFD and CRISPR-Bulge --
    build_report()'s own 'By CFD score' / 'By CRISPR-Bulge score' subsections
    (the real complete-search 'Key graphical report'), reusing each
    haplotype's own already-rendered
    `imgs/CRISPRme_{CFD,CRISPR-Bulge}_top_1000_log_for_main_text_<guide>.png`
    (written automatically by that haplotype's own complete-search run,
    same file the live results page's 'CFD score, top 1000 off-targets'
    section already re-embeds) -- no new plot-generation code, and nothing
    that needs to run at combined-report-build time beyond reading a file
    that already exists by then (both haplotype searches finish before
    reconciliation, which is what triggers this report). All-red/reference-
    only is the CORRECT rendering here (assembly-search has no VCF), not a
    degraded case.

    Deliberately includes CRISPR-Bulge here even though the live results page's
    own CFD-plot section deliberately excludes it ('per request', see that
    section's own comment) -- that was a scope call for the interactive
    page, not a reason to omit it from a static report whose whole point is
    matching complete-search's real report structure."""
    blocks = []
    # 'score' is ALSO part of the image filename (CRISPRme_{score}_top_1000_...), so the
    # key must match the plot files the scorer wrote ('CRISPR_BULGE', underscore);
    # only the display label follows the active scorer.
    for score, label in (("CFD", "CFD score"), ("CRISPR_BULGE", scorer_label() + " score")):
        cols = []
        for hap, hap_label in (("paternal", "Paternal"), ("maternal", "Maternal")):
            hap_dir = hap_dirs.get(hap)
            hap_name = hap_output_names.get(hap)
            if not hap_dir or not hap_name:
                continue
            img_path = os.path.join(
                hap_dir, "imgs", f"CRISPRme_{score}_top_1000_log_for_main_text_{guide}.png"
            )
            uri = _encode_png_file(img_path)
            if not uri:
                continue
            cols.append(
                f'<div style="flex:1 1 0;min-width:0"><h4 style="text-align:center">{hap_label}</h4>'
                f'<img src="{uri}" style="max-width:100%" alt="{hap_label} top 1000 by {label}"></div>'
            )
        if cols:
            blocks.append(
                f"<h3>By {label}</h3>"
                f'<div style="display:flex;flex-wrap:wrap;gap:1.5em;align-items:flex-start">'
                + "".join(cols) + "</div>"
            )
    return "\n".join(blocks)


def _raw_haplotype_perfect_matches(hap_dir, guide=None):
    """0-mismatch/0-bulge rows straight from one haplotype's OWN
    `integrated_results.tsv`, in that haplotype's native (chrom-aliased but
    NOT hg38-lifted) coordinates -- catches a perfect match sitting in
    sequence liftOver couldn't place on hg38 at all, which the reconciled
    combined table (and thus a check against combined_df alone) silently
    drops with no trace (see `paternal`/`maternal_offtargets_not_lifted.bed`,
    written by `reconcile_haplotypes()`). Real case found 2026-09-10: a
    guide's only paternal perfect match at a pericentromeric-repeat locus
    that liftOver rejects -- invisible to every reconciled-table-only view,
    which is exactly the kind of site this whole feature exists to surface."""
    if not hap_dir:
        return []
    integrated_tsv = resolve_integrated_tsv(hap_dir)
    if integrated_tsv is None:
        return []
    try:
        compression = "gzip" if integrated_tsv.endswith(".gz") else None
        df = pd.read_csv(
            integrated_tsv, sep="\t", dtype=str, compression=compression,
            na_filter=False, low_memory=False,
        )
    except (OSError, pd.errors.ParserError):
        return []
    cols = _resolve(df.columns, list(_COLS.keys()))
    if guide and "guide" in cols and cols["guide"] in df.columns:
        guide_mask = df[cols["guide"]].astype(str).str.strip() == str(guide).strip()
        if guide_mask.any():
            df = df[guide_mask]
    mm_col, b_col = "Mismatches_(fewest_mm+b)", "Bulges_(fewest_mm+b)"
    if mm_col not in df.columns or b_col not in df.columns:
        return []
    mm = pd.to_numeric(df[mm_col], errors="coerce")
    b = pd.to_numeric(df[b_col], errors="coerce")
    perfect = df[(mm == 0) & (b == 0)]
    chrom_col = "Chromosome" if "Chromosome" in df.columns else cols.get("chr")
    start_col = "Start_coordinate_(fewest_mm+b)"
    strand_col = "Strand_(fewest_mm+b)"
    if chrom_col is None or chrom_col not in df.columns or start_col not in df.columns:
        return []
    return [
        {
            "chrom": row.get(chrom_col, "?"),
            "pos": row.get(start_col, "?"),
            "strand": row.get(strand_col, "") if strand_col in df.columns else "",
        }
        for _, row in perfect.iterrows()
    ]


def _combined_perfect_match_banner(combined_df, hap_dirs=None, guide=None):
    """Adapted from render_perfect_match_banner()'s real concept AND its
    real two-tier styling -- amber "here's your presumed on-target" for
    exactly one physical site, red "no unambiguous on-target" warning for
    2+ -- not a call to that function itself, since it's built on the
    REF/ALT validation-panel object, which doesn't exist here.

    Covers TWO disjoint sources, both real physical perfect matches:
      1. Mappable -- reconciled combined_df rows (real hg38 coordinate),
         tagged both haplotypes / paternal only / maternal only. Counts a
         physical SITE (reconciled row), not a per-haplotype tally: a
         `both`-origin row where paternal AND maternal independently show 0
         mismatches/0 bulges is one physical location, counted once via a
         per-row OR mask (`max()` of two independent per-haplotype counts
         would undercount two genuinely distinct paternal-only +
         maternal-only perfect matches as one).
      2. Non-mappable -- perfect matches in `_raw_haplotype_perfect_matches()`
         that DON'T appear anywhere in combined_df for that haplotype (i.e.
         liftOver rejected them: 2026-09-10, requested after a user found a
         paternal-only perfect match this way that the mappable-only check
         above silently missed entirely). Never tagged "both": a
         non-mappable site has no hg38 anchor to match the other haplotype
         against, so cross-haplotype identity genuinely isn't knowable here
         without the impg matched-orientation reconciliation (separate,
         not-yet-merged branch).
    Every listed site names its haplotype(s) AND its mappable/non-mappable
    status, in the same both/paternal-only/maternal-only /
    mappable/non-mappable terminology used throughout the rest of this
    report (Section 1's coverage counts, the haplotype-coverage figure)."""
    if combined_df.empty and not hap_dirs:
        return ""

    def _perfect_mask(mm_col, b_col):
        if mm_col not in combined_df.columns or b_col not in combined_df.columns:
            return pd.Series(False, index=combined_df.index)
        mm = pd.to_numeric(combined_df[mm_col], errors="coerce")
        b = pd.to_numeric(combined_df[b_col], errors="coerce")
        return (mm == 0) & (b == 0)

    pat_mask = _perfect_mask("Mismatches_(fewest_mm+b)_paternal", "Bulges_(fewest_mm+b)_paternal")
    mat_mask = _perfect_mask("Mismatches_(fewest_mm+b)_maternal", "Bulges_(fewest_mm+b)_maternal")
    is_perfect = pat_mask | mat_mask

    entries = []  # list of pre-escaped "<loc> <em>[tag]</em>" strings
    known_native = {"paternal": set(), "maternal": set()}
    for idx, row in combined_df[is_perfect].iterrows():
        chrom = row.get("hg38_chr", "?")
        pos = row.get("hg38_start", "?")
        strand = row.get("Strand_(fewest_mm+b)", "")
        loc = f"{chrom}:{pos}" + (f" ({strand})" if strand else "")
        in_pat, in_mat = bool(pat_mask.loc[idx]), bool(mat_mask.loc[idx])
        tag = (
            "both haplotypes, mappable to hg38" if in_pat and in_mat
            else "paternal only, mappable to hg38" if in_pat
            else "maternal only, mappable to hg38"
        )
        entries.append(f"{_esc(loc)} <em>[{tag}]</em>")
        for hap, in_hap, chr_col, start_col in (
            ("paternal", in_pat, "Chromosome_paternal", "Start_coordinate_(fewest_mm+b)_paternal"),
            ("maternal", in_mat, "Chromosome_maternal", "Start_coordinate_(fewest_mm+b)_maternal"),
        ):
            if in_hap and chr_col in combined_df.columns and start_col in combined_df.columns:
                known_native[hap] |= _known_native_keys(
                    pd.Series([row.get(chr_col)]), pd.Series([row.get(start_col)])
                )

    for hap, label in (("paternal", "paternal"), ("maternal", "maternal")):
        for hit in _raw_haplotype_perfect_matches((hap_dirs or {}).get(hap), guide):
            key = (str(hit["chrom"]), _canon_pos(hit["pos"]))
            if key in known_native[hap]:
                continue  # already listed above via the mappable branch
            loc = f"{hit['chrom']}:{hit['pos']}" + (f" ({hit['strand']})" if hit["strand"] else "")
            entries.append(f"{_esc(loc)} <em>[{label} only, non-mappable to hg38]</em>")

    n_perfect = len(entries)
    if n_perfect == 0:
        return ""

    site_list = ", ".join(entries[:20])
    if n_perfect > 20:
        site_list += ", &hellip;"

    if n_perfect >= 2:
        return (
            '<div style="border:2px solid #dc2626;background:#fef2f2;'
            'padding:0.9em 1.1em;margin:1em 0;border-radius:6px">'
            '<p style="margin:0 0 0.4em;color:#991b1b;font-size:1.1em">'
            "<strong>&#9888; Multiple perfect matches &mdash; no unambiguous "
            "on-target.</strong></p>"
            f'<p style="margin:0">This guide matches <strong>{n_perfect}</strong> '
            "distinct genomic sites with <strong>0 mismatches and 0 bulges</strong> "
            "(a site found on both haplotypes counts once). The intended on-target "
            "cannot be determined from sequence alone &mdash; <strong>every one is "
            "a candidate cut site</strong>, including any non-mappable one (detail "
            "for those is in that haplotype's own report, linked below). "
            f"Sites: {site_list}.</p></div>"
        )
    return (
        '<div style="border-left:4px solid #d97706;background:#fffbeb;'
        'padding:0.6em 0.9em;margin:1em 0">'
        f"<p style=\"margin:0\"><strong>Perfect match:</strong> one genomic site "
        f"matches with 0 mismatches / 0 bulges ({site_list}) &mdash; the presumed "
        "on-target. If it's tagged non-mappable, it has no hg38 coordinate; see "
        "that haplotype's own report (linked below) for its native-coordinate "
        "detail.</p></div>"
    )


def _reconciled_cb(recon_df, hap_dirs):
    """CRISPR-Bulge scores for RECONCILED (hg38) rows, joined from each haplotype's own
    ``integrated_results.tsv``. The reconcile output (combined_hg38.tsv) only projects the
    ``_(fewest_mm+b)`` alignment, which carries NO CRISPR-Bulge; but the site's native
    per-haplotype coordinate IS kept (``Chromosome_<hap>`` / ``Start_coordinate_(fewest_mm+b)_<hap>``),
    so we look that row up in the haplotype's integrated_results and take its
    ``CRISPR_BULGE_score_(highest_CRISPR_BULGE)`` -- the site's own best-CB alignment -- then MAX
    across the haplotype(s) it reconciled from (worst-case, matching ``_recon_cfd``). Tolerant of
    the known +/-1 bp native-coordinate off-by-one (see ``_known_native_keys``). Returns a float
    Series aligned to ``recon_df.index`` (NaN where no per-haplotype CB is found -- a lookup miss is
    left blank, never fabricated). CFD stays ``_(fewest_mm+b)``; this adds CB from the best-CB rep,
    the same two-independent-alignments convention the standard report's two score columns use."""
    out = pd.Series(np.nan, index=recon_df.index, dtype=float)
    # Per-row guide of each reconciled row (the panel carries "_recon_guide"). The LUT is
    # keyed by (guide, chrom, pos) and matched on this, so on a MULTI-GUIDE assembly search
    # a reconciled row never takes another guide's CRISPR-Bulge from a locus within +/-1 bp
    # (the same guide scoping _haplotype_private_frame applies). If either side lacks a guide
    # column the key degrades to None on both and the single-guide behaviour is unchanged.
    rg = (recon_df["_recon_guide"].astype(str).str.strip()
          if "_recon_guide" in recon_df.columns else None)
    for hap, chr_col, start_col in (
        ("paternal", "Chromosome_paternal", "Start_coordinate_(fewest_mm+b)_paternal"),
        ("maternal", "Chromosome_maternal", "Start_coordinate_(fewest_mm+b)_maternal"),
    ):
        hap_dir = (hap_dirs or {}).get(hap)
        if not hap_dir or chr_col not in recon_df.columns or start_col not in recon_df.columns:
            continue
        tsv = resolve_integrated_tsv(hap_dir)
        if tsv is None:
            continue
        try:
            hd = pd.read_csv(tsv, sep="\t", dtype=str, na_filter=False, low_memory=False,
                             compression="gzip" if str(tsv).endswith(".gz") else None)
        except (OSError, pd.errors.ParserError):
            continue
        hc = _resolve(hd.columns, list(_COLS.keys()))
        chrom_c, cb_c = hc.get("chrom"), hc.get("crispr_bulge")
        pos_c = "Start_coordinate_(fewest_mm+b)"
        if not (chrom_c and cb_c and chrom_c in hd.columns
                and cb_c in hd.columns and pos_c in hd.columns):
            continue
        guide_c = hc.get("guide")
        gcol = (hd[guide_c].astype(str).str.strip().tolist()
                if (guide_c and guide_c in hd.columns) else None)
        cbv = pd.to_numeric(hd[cb_c], errors="coerce").tolist()
        chroms = hd[chrom_c].astype(str).tolist()
        poss = list(hd[pos_c])
        guides = gcol if gcol is not None else [None] * len(chroms)
        lut = {}  # (guide, chrom, pos_str) -> max CB, indexed at pos and pos+/-1 (off-by-one)
        for g, ch, praw, v in zip(guides, chroms, poss, cbv):
            if v != v:  # NaN
                continue
            try:
                pi = int(_canon_pos(praw))
            except (TypeError, ValueError):
                continue
            for pp in (pi - 1, pi, pi + 1):
                k = (g, ch, str(pp))
                if v > lut.get(k, float("-inf")):
                    lut[k] = v
        rgl = rg.tolist() if rg is not None else [None] * len(recon_df)
        hap_cb = pd.Series(
            [lut.get((g, c, _canon_pos(s)), np.nan)
             for g, c, s in zip(rgl, recon_df[chr_col].astype(str), recon_df[start_col])],
            index=recon_df.index, dtype=float)
        out = pd.concat([out, hap_cb], axis=1).max(axis=1)
    return out


def _reconciled_panel_frame(combined_df):
    """Adapt combined_df's per-haplotype-suffixed schema into ONE plain frame
    + a `cols` mapping, so the REAL `select_worstcase_panel()` /
    `build_validation_panel()` / `render_validation_panel()` (complete-search's
    own Section-4 machinery, unmodified) can run directly on RECONCILED
    (mappable-to-hg38) sites -- one row per physical site, the same hybrid
    worst-case algorithm and thresholds as every other panel in this report.

    A reconciled `both`-origin row carries TWO independent scores (paternal
    + maternal); the worst-case-relevant one is whichever haplotype makes
    the site look MOST concerning: CFD MAX across the haplotype(s) it was
    found on, mismatches+bulges MIN (fewer edits = closer sequence = more
    concerning). A paternal_only/maternal_only row has real values on only
    one side (the other is NaN), so max/min collapse to that single real
    value automatically -- no special-casing needed.

    No CRISPR-Bulge here: the reconciled table only bundles the fewest-mm+b
    projection (no highest_CRISPR_BULGE columns), so this panel's threshold table
    has no CRISPR-Bulge section -- a real, documented gap (each haplotype's OWN
    panel below does have CRISPR-Bulge), not a bug.

    No REF/ALT/variant distinction either (deliberately un-set in `cols`):
    assembly-search never runs with `--vcf`, and combined_df's OWN "origin"
    column already means something else (both/paternal_only/maternal_only,
    NOT ref/alt) -- mapping it as if it were complete-search's REF/ALT
    "origin" would silently corrupt `partition_masks()`'s variant/reference
    split, so it is never referenced here."""
    df = combined_df.copy()
    cfd_p = pd.to_numeric(df.get("CFD_score_(fewest_mm+b)_paternal"), errors="coerce")
    cfd_m = pd.to_numeric(df.get("CFD_score_(fewest_mm+b)_maternal"), errors="coerce")
    mm_p = pd.to_numeric(df.get("Mismatches_(fewest_mm+b)_paternal"), errors="coerce")
    b_p = pd.to_numeric(df.get("Bulges_(fewest_mm+b)_paternal"), errors="coerce")
    mm_m = pd.to_numeric(df.get("Mismatches_(fewest_mm+b)_maternal"), errors="coerce")
    b_m = pd.to_numeric(df.get("Bulges_(fewest_mm+b)_maternal"), errors="coerce")
    # NOTE: named "_recon_*", NOT "_cfd"/"_mmb" -- select_worstcase_panel()
    # internally builds its OWN working columns literally named "_cfd"/
    # "_crispr_bulge"/"_mmb"/"_severity"/"_hard" (for sorting) and DROPS them
    # before returning. Naming these the same got silently overwritten then
    # dropped, wiping every real value to "-" in the exported TSV (caught
    # 2026-09-10 by checking the actual bundled panel TSV, not just that the
    # code ran without error).
    df["_recon_cfd"] = pd.concat([cfd_p, cfd_m], axis=1).max(axis=1)
    _mmb_p, _mmb_m = mm_p + b_p, mm_m + b_m
    df["_recon_mmb"] = pd.concat([_mmb_p, _mmb_m], axis=1).min(axis=1)
    # separate mm/bulges from whichever haplotype contributed _recon_mmb (the
    # same argmin source), so the curated Mismatches/Bulges columns aren't
    # blank for reconciled rows -- ties (both haplotypes equal) fall to
    # paternal, matching pandas' own `<=` default.
    _pat_is_min = (_mmb_p <= _mmb_m) | _mmb_m.isna()
    df["_recon_mm"] = mm_p.where(_pat_is_min, mm_m)
    df["_recon_bulges"] = b_p.where(_pat_is_min, b_m)
    # Same argmin source for the aligned sequence -- NOT ambiguous: it's
    # whichever haplotype's own alignment produced the mm+b/CFD shown on
    # this row, so showing that haplotype's real aligned string is exactly
    # consistent with the rest of the row (2026-09-10, added after a user
    # asked why this column was blank for reconciled rows -- it doesn't
    # have to be).
    if "Aligned_protospacer+PAM_REF_(fewest_mm+b)_paternal" in df.columns:
        df["_recon_aln_ref"] = df["Aligned_protospacer+PAM_REF_(fewest_mm+b)_paternal"].where(
            _pat_is_min, df.get("Aligned_protospacer+PAM_REF_(fewest_mm+b)_maternal")
        )
        df["_recon_aln_alt"] = df["Aligned_protospacer+PAM_ALT_(fewest_mm+b)_paternal"].where(
            _pat_is_min, df.get("Aligned_protospacer+PAM_ALT_(fewest_mm+b)_maternal")
        )
    df["_recon_guide"] = (
        df["Spacer+PAM_paternal"].combine_first(df["Spacer+PAM_maternal"])
        if "Spacer+PAM_paternal" in df.columns and "Spacer+PAM_maternal" in df.columns
        else df.get("Spacer+PAM_paternal", df.get("Spacer+PAM_maternal"))
    )
    df["_recon_strand"] = df.get("Strand_(fewest_mm+b)")
    cols = {
        "cfd": "_recon_cfd", "mmb": "_recon_mmb", "mm": "_recon_mm",
        "bulges": "_recon_bulges", "chrom": "hg38_chr", "pos": "hg38_start",
        "strand": "_recon_strand", "guide": "_recon_guide",
    }
    if "_recon_aln_ref" in df.columns:
        cols["aln_ref"] = "_recon_aln_ref"
        cols["aln_alt"] = "_recon_aln_alt"
    return df, cols


def _haplotype_private_frame(hap_dir, combined_df, chr_col, start_col, guide=None):
    """The NON-MAPPABLE subset of one haplotype's own `integrated_results.tsv`
    (real standard complete-search schema, `cols` via the real `_resolve()`)
    -- rows whose (chrom, pos) never appear in combined_df's `chr_col`/
    `start_col` pair, i.e. liftOver rejected them. Disjoint from
    `_reconciled_panel_frame()`'s rows by construction (that one is built
    FROM combined_df, which by definition holds only what DID reconcile),
    and disjoint from the OTHER haplotype's private frame too (each is
    scoped to its own haplotype's own native coordinates) -- the two
    private panels never recommend against overlapping site sets."""
    if not hap_dir:
        return None, None
    integrated_tsv = resolve_integrated_tsv(hap_dir)
    if integrated_tsv is None:
        return None, None
    try:
        compression = "gzip" if integrated_tsv.endswith(".gz") else None
        df = pd.read_csv(
            integrated_tsv, sep="\t", dtype=str, compression=compression,
            na_filter=False, low_memory=False,
        )
    except (OSError, pd.errors.ParserError):
        return None, None
    cols = _resolve(df.columns, list(_COLS.keys()))
    if guide and "guide" in cols and cols["guide"] in df.columns:
        guide_mask = df[cols["guide"]].astype(str).str.strip() == str(guide).strip()
        if guide_mask.any():
            df = df[guide_mask]
    df = dedupe_reference_rows(df, cols)
    chrom_col = cols.get("chrom")
    pos_col = "Start_coordinate_(fewest_mm+b)"
    if chrom_col is None or chrom_col not in df.columns or pos_col not in df.columns:
        return None, None

    # Identity lookup, tolerant of both the float-vs-string mismatch AND the
    # +/-1bp liftOver off-by-one (see `_known_native_keys()`'s own
    # docstring for both real bugs this caught 2026-09-10 -- this function's
    # "private" count was first 578/597, this haplotype's ENTIRE raw
    # off-target set, then 46/37, still roughly double the real ~23/20
    # non-mappable count, before both were found and fixed).
    known = set()
    if chr_col in combined_df.columns and start_col in combined_df.columns:
        known = _known_native_keys(combined_df[chr_col], combined_df[start_col])
    is_private = ~pd.Series(
        list(zip(df[chrom_col].astype(str), df[pos_col].map(_canon_pos))), index=df.index
    ).apply(lambda k: k in known)
    return df[is_private], cols


# Assembly-only curated columns, APPENDED after the shared curated set rather
# than added to CURATED_COLUMNS -- exactly how `Site_category` is already handled
# (see _curated_frame_with_category). CURATED_COLUMNS/_COLS are shared with
# complete-search, so an entry there would put these columns in a complete-search
# report too, rendering "-" and recreating the very bug this module now avoids.
#
# `Haplotype_origin` is deliberately NOT the curated "origin" kind: that kind is
# the VCF REF/ALT_origin column, partition_masks() reads `origin == "alt"` as its
# variant-mask fallback, and the combined table's own "origin" means something
# else entirely (both/paternal_only/maternal_only). Mapping one onto the other
# would silently corrupt the variant/reference split.
_ASSEMBLY_EXTRA_COLS = (
    ("Haplotype_origin", "_pv_hap_origin"),
    ("hg38_end", "_pv_hg38_end"),
    ("hg38_orientation", "_pv_hg38_orientation"),
    ("hg38_lift_confidence", "_pv_hg38_lift_conf"),
    ("n_copies_paternal", "_pv_n_copies_pat"),
    ("n_copies_maternal", "_pv_n_copies_mat"),
    ("copy_loci_paternal", "_pv_copy_loci_pat"),
    ("copy_loci_maternal", "_pv_copy_loci_mat"),
)


def _blank_to_missing(value):
    """CURATED_MISSING for anything the report counts as absent, else the value."""
    return CURATED_MISSING if _is_na(value) else str(value)


# "-" is CURATED_MISSING, so a reverse orientation reported as "-" would be
# indistinguishable from "this row has no hg38 orientation at all" (every
# non-mappable row). Report the orientation in words instead; the combined TSV
# keeps the +/- form.
_ORIENTATION_WORDS = {"+": "forward", "-": "reverse"}


def _collapse_haplotype_value(pat, mat):
    """Collapses a per-haplotype value into one column.

    The two haplotypes agree on orientation for all but a handful of sites
    (135 paternal / 195 maternal reverse-oriented out of ~33k), so two columns
    would be near-duplicates. The collapse rule:

    * both present and equal -> that value;
    * both present and DIFFERENT -> ``"<paternal>/<maternal>"``, so a genuine
      disagreement is visible instead of one side being silently picked;
    * only one present (a ``paternal_only``/``maternal_only`` site) -> that one;
    * neither -> ``CURATED_MISSING``.
    """
    p, m = _blank_to_missing(pat), _blank_to_missing(mat)
    if p == CURATED_MISSING:
        return m
    if m == CURATED_MISSING:
        return p
    return p if p == m else f"{p}/{m}"


def _collapse_lift_confidence(pat, mat):
    """Like `_collapse_haplotype_value`, but `one_end` always wins.

    `one_end` means that side's coordinate is partly EXTRAPOLATED rather than
    lifted. A row whose two haplotypes disagree is still a row with a partly
    extrapolated coordinate, so collapsing to the more confident of the two
    would hide exactly the caveat the column exists to carry.
    """
    p, m = _blank_to_missing(pat), _blank_to_missing(mat)
    present = [v for v in (p, m) if v != CURATED_MISSING]
    if not present:
        return CURATED_MISSING
    return LIFT_ONE_END_LABEL if LIFT_ONE_END_LABEL in present else present[0]


def _decide_assembly_extra_columns(pooled_df):
    """Which assembly-only columns to emit, decided ONCE for the whole run.

    Returns the `_ASSEMBLY_EXTRA_COLS` headers that have at least one real value
    anywhere in the full pooled frame. Every exported table then gets that same
    column set, so a reader can diff two downloads from one report. Deciding it
    per table would couple the schema to the filter: a column with values only in
    low-CFD rows would vanish from `cfd_ge_0.50.tsv` and stay in `cfd_ge_0.05.tsv`.
    """
    active = []
    for header, pooled_col in _ASSEMBLY_EXTRA_COLS:
        if pooled_df is None or pooled_col not in pooled_df.columns:
            continue
        if any(v != CURATED_MISSING and not _is_na(v) for v in pooled_df[pooled_col]):
            active.append(header)
    return active


def _assembly_extra_values(recon_df):
    """The assembly-only column values for the reconciled rows.

    `hg38_end` is the end of whichever haplotype supplied the reported `CFD`.
    The curated `CFD` is max(paternal, maternal), so pairing `Position` with the
    OTHER haplotype's end would describe a span no single reported score belongs
    to. Caveat worth knowing: `hg38_start` is the reconciliation's merge key and
    equals the paternal site's own start, so a maternal end paired with it can be
    1-2bp out on the few sites where the two haplotypes' lifted starts differ
    within the 3bp merge tolerance (13 of 30,053 on HG01255). Paternal spans are
    exact.
    """
    cfd_p = pd.to_numeric(recon_df.get("CFD_score_(fewest_mm+b)_paternal"), errors="coerce")
    cfd_m = pd.to_numeric(recon_df.get("CFD_score_(fewest_mm+b)_maternal"), errors="coerce")
    end_p = recon_df.get("hg38_end_paternal")
    end_m = recon_df.get("hg38_end_maternal")

    def _end(idx):
        p = None if end_p is None else end_p.get(idx)
        m = None if end_m is None else end_m.get(idx)
        if _is_na(p):
            return _blank_to_missing(m)
        if _is_na(m):
            return _blank_to_missing(p)
        vp, vm = cfd_p.get(idx), cfd_m.get(idx)
        # >= so a tie keeps the paternal end, which pairs exactly with hg38_start
        take_p = not (pd.notna(vm) and (pd.isna(vp) or vm > vp))
        return _blank_to_missing(p if take_p else m)

    def _col(name):
        return recon_df.get(name)

    def _pick(series, idx):
        return None if series is None else series.get(idx)

    orient_p, orient_m = _col("hg38_orientation_paternal"), _col("hg38_orientation_maternal")
    lift_p, lift_m = _col("hg38_lift_confidence_paternal"), _col("hg38_lift_confidence_maternal")
    origin = _col("origin")
    out = {
        "_pv_hap_origin": [_blank_to_missing(_pick(origin, i)) for i in recon_df.index],
        "_pv_hg38_end": [_end(i) for i in recon_df.index],
        "_pv_hg38_orientation": [
            _collapse_haplotype_value(
                _ORIENTATION_WORDS.get(_pick(orient_p, i), _pick(orient_p, i)),
                _ORIENTATION_WORDS.get(_pick(orient_m, i), _pick(orient_m, i)),
            )
            for i in recon_df.index
        ],
        "_pv_hg38_lift_conf": [
            _collapse_lift_confidence(_pick(lift_p, i), _pick(lift_m, i))
            for i in recon_df.index
        ],
    }
    for pooled_col, src in (
        ("_pv_n_copies_pat", "n_copies_paternal"),
        ("_pv_n_copies_mat", "n_copies_maternal"),
        ("_pv_copy_loci_pat", "copy_loci_paternal"),
        ("_pv_copy_loci_mat", "copy_loci_maternal"),
    ):
        series = _col(src)
        is_count = pooled_col.startswith("_pv_n_copies")
        vals = []
        for i in recon_df.index:
            v = _blank_to_missing(_pick(series, i))
            if is_count and v != CURATED_MISSING:
                # a count, not a measurement: "1", never "1.0"
                try:
                    v = str(int(float(v)))
                except (TypeError, ValueError):
                    pass
            vals.append(v)
        out[pooled_col] = vals
    return out


def _pooled_validation_frame(combined_df, hap_dirs, guide):
    """ONE frame pooling all three disjoint site categories (reconciled/
    paternal-private/maternal-private) into a single, consistently-scored
    ranking -- built 2026-09-10 to replace an earlier three-SEPARATE-panels
    design after real user feedback: three disjoint panels are correct
    methodology, but a reader who opens only the first (reconciled) one --
    the intuitive place to start -- never learns a non-mappable site
    exists at all, even when it's the guide's ONLY perfect match (a real
    case this exact run hits). A single ranked list that already contains
    every category can't be partially read that way; disjointness is kept
    as INFORMATION (a `Site_category` column on every row, threaded through
    by the caller) rather than as separate documents.

    Every row is scored on its FEWEST-mismatches+bulges alignment,
    deliberately -- NOT complete-search's own per-haplotype default
    (highest-CFD alignment), because the reconciled category's schema only
    ever carries a fewest-mm+b CFD (see `_reconciled_panel_frame()`); mixing
    a fewest-mm+b-sourced CFD for reconciled rows with a highest-CFD-sourced
    one for private rows would silently compare two different alignments'
    scores as if they were the same kind of number. This means a
    paternal-/maternal-private row's CFD/mismatches+bulges here can differ
    slightly from what that SAME site shows in that haplotype's own bundled
    report.html (which uses the real complete-search default) -- a real,
    deliberate, documented tradeoff in favor of pooled-ranking correctness.

    CRISPR-Bulge has no fewest-mm+b projection in the raw data AT ALL (checked
    directly: only `CRISPR_BULGE_score_(highest_CRISPR_BULGE)` exists) -- private rows
    use that (the only CRISPR-Bulge number that exists), reconciled rows get NaN
    (that schema carries no CRISPR-Bulge yet). Real, visible, partial column, not
    fabricated.

    Returns ``(pooled_df, cols)`` -- `cols` is a standard `_COLS`-shaped
    mapping so `select_worstcase_panel()`/`build_validation_panel()`/
    `select_top()`/`build_table_html()` all run UNMODIFIED on it. Every row
    also carries `_pv_category` (not part of `cols`, not written into any
    curated column automatically -- callers thread it through explicitly,
    e.g. via `_curated_frame_with_category()`)."""
    parts = []

    recon_df, _rc = _reconciled_panel_frame(combined_df)
    if recon_df is not None and not recon_df.empty:
        # CRISPR-Bulge for reconciled rows: joined from each haplotype's own
        # integrated_results (the site's best-CB alignment), since the reconcile output
        # only projects the fewest-mm+b alignment (which has no CRISPR-Bulge). See
        # _reconciled_cb. CFD stays fewest-mm+b; CB is the site's own best-CB rep -- the
        # same two-alignment convention the standard report uses.
        _recon_cb = _reconciled_cb(recon_df, hap_dirs)
        parts.append(pd.DataFrame({
            "Spacer+PAM": recon_df["_recon_guide"],
            "Chromosome": recon_df["hg38_chr"],
            "Start_coordinate": recon_df["hg38_start"],
            "Strand": recon_df["_recon_strand"],
            "Aligned_protospacer+PAM_REF": recon_df.get("_recon_aln_ref"),
            "Aligned_protospacer+PAM_ALT": recon_df.get("_recon_aln_alt"),
            "Mismatches": recon_df["_recon_mm"],
            "Bulges": recon_df["_recon_bulges"],
            "Mismatches+bulges": recon_df["_recon_mmb"],
            "CFD_score": recon_df["_recon_cfd"],
            "CRISPR_BULGE_score": _recon_cb,
            "_pv_category": "Reconciled (hg38)",
            # Per-kind annotation columns, so the curated view can read them (see
            # _ANNOTATION_KINDS / _COLS). ONLY the reconciled rows can carry an
            # annotation: the per-haplotype private rows below have no hg38
            # coordinate, so nothing was looked up for them and they are left
            # blank, which _is_na() renders as "-" -- a different statement from
            # "the screen ran and found nothing".
            **{c: recon_df[c] for c in _POOLED_ANNOTATION_COLS if c in recon_df.columns},
            **_assembly_extra_values(recon_df),
        }))

    for hap, chr_col, start_col, label in (
        ("paternal", "Chromosome_paternal", "Start_coordinate_(fewest_mm+b)_paternal",
         "Paternal-private (non-mappable)"),
        ("maternal", "Chromosome_maternal", "Start_coordinate_(fewest_mm+b)_maternal",
         "Maternal-private (non-mappable)"),
    ):
        hap_origin_label = f"{hap}_only"
        priv_df, _pc = _haplotype_private_frame(hap_dirs.get(hap), combined_df, chr_col, start_col, guide)
        if priv_df is None or priv_df.empty:
            continue
        parts.append(pd.DataFrame({
            "Spacer+PAM": priv_df.get("Spacer+PAM", ""),
            "Chromosome": priv_df.get("Chromosome"),
            "Start_coordinate": priv_df.get("Start_coordinate_(fewest_mm+b)"),
            "Strand": priv_df.get("Strand_(fewest_mm+b)"),
            "Aligned_protospacer+PAM_REF": priv_df.get("Aligned_protospacer+PAM_REF_(fewest_mm+b)"),
            "Aligned_protospacer+PAM_ALT": priv_df.get("Aligned_protospacer+PAM_ALT_(fewest_mm+b)"),
            "Mismatches": pd.to_numeric(priv_df.get("Mismatches_(fewest_mm+b)"), errors="coerce"),
            "Bulges": pd.to_numeric(priv_df.get("Bulges_(fewest_mm+b)"), errors="coerce"),
            "Mismatches+bulges": pd.to_numeric(priv_df.get("Mismatches+bulges_(fewest_mm+b)"), errors="coerce"),
            "CFD_score": pd.to_numeric(priv_df.get("CFD_score_(fewest_mm+b)"), errors="coerce"),
            "CRISPR_BULGE_score": pd.to_numeric(priv_df.get("CRISPR_BULGE_score_(highest_CRISPR_BULGE)"), errors="coerce"),
            "_pv_category": label,
            **{c: "" for c in _POOLED_ANNOTATION_COLS if c in combined_df.columns},
            # a private row has no hg38 coordinate, so none of the hg38-side
            # columns apply to it; Haplotype_origin is the one that does
            **{pooled_col: (hap_origin_label if pooled_col == "_pv_hap_origin"
                            else CURATED_MISSING)
               for _h, pooled_col in _ASSEMBLY_EXTRA_COLS},
        }))

    if not parts:
        return pd.DataFrame(), {}
    pooled = pd.concat(parts, ignore_index=True)
    cols = {
        "guide": "Spacer+PAM", "chrom": "Chromosome", "pos": "Start_coordinate",
        "strand": "Strand", "mm": "Mismatches", "bulges": "Bulges",
        "mmb": "Mismatches+bulges", "cfd": "CFD_score", "crispr_bulge": "CRISPR_BULGE_score",
    }
    if "Aligned_protospacer+PAM_REF" in pooled.columns:
        cols["aln_ref"] = "Aligned_protospacer+PAM_REF"
        cols["aln_alt"] = "Aligned_protospacer+PAM_ALT"
    # An annotation kind is mapped only when its source column actually came
    # through. assembly_annotate already omits a kind that has no values anywhere,
    # so a mapped kind is a populated kind -- and an UNmapped kind is what makes
    # _active_columns() drop its curated column instead of rendering a column of
    # "-" that implies a screen nobody performed.
    for _kind in _POOLED_ANNOTATION_KINDS:
        _src = _COLS[_kind][0]
        if _src in pooled.columns:
            cols[_kind] = _src
    return pooled, cols


def _curated_frame_with_category(
    sub_df, cols, has_crispr_bulge, category_series, start_rank=1, pooled_df=None
):
    """`build_curated_frame()`'s real curated columns plus the assembly-only ones.

    `Site_category` and everything in `_ASSEMBLY_EXTRA_COLS` are looked up by
    ORIGINAL index (from `category_series` / `pooled_df`, i.e. the pooled frame's
    own `_pv_*` columns), so they survive `select_worstcase_panel()`'s and
    `select_top()`'s sort/filter/head() -- all index-preserving.

    Appending here, rather than adding entries to `CURATED_COLUMNS`, is what keeps
    these columns off a complete-search report: that tuple is shared, and
    `build_report()` never calls this function.
    """
    frame = build_curated_frame(sub_df, cols, has_crispr_bulge, start_rank=start_rank)
    frame["Site_category"] = [category_series.get(idx, CURATED_MISSING) for idx in sub_df.index]
    if pooled_df is not None:
        # The run-wide schema when one has been decided (_decide_assembly_extra_
        # columns, from the FULL pooled frame); otherwise fall back to deciding
        # from this frame alone. Using the run-wide set is what makes every
        # exported table share one column set instead of each reflecting whatever
        # its own filter happened to keep.
        active = _ASSEMBLY_EXTRA_ACTIVE
        for header, pooled_col in _ASSEMBLY_EXTRA_COLS:
            if active is not None and header not in active:
                continue
            if pooled_col not in pooled_df.columns:
                # in the run-wide schema but missing from this frame: emit it
                # blank rather than silently narrowing this table's schema
                if active is not None:
                    frame[header] = CURATED_MISSING
                continue
            series = pooled_df[pooled_col]
            values = [series.get(idx, CURATED_MISSING) for idx in sub_df.index]
            if active is not None:
                frame[header] = values
                continue
            # no run-wide schema (a direct call, e.g. from a test): a column with
            # nothing in it anywhere is what this module avoids elsewhere, so
            # don't introduce one here either. CURATED_MISSING ("-") is NOT in
            # _NA_TOKENS, so test it explicitly.
            if any(v != CURATED_MISSING and not _is_na(v) for v in values):
                frame[header] = values
    return frame


def _render_curated_table_html(curated, datasets=""):
    """Generalizes `build_table_html()`'s exact rendering (same CSS classes,
    same <code>-wrapped aligned-sequence cell, same MAF em-dash+footnote) to
    ANY curated-shaped frame -- specifically one that already has an extra
    `Site_category` column appended (`_curated_frame_with_category()`),
    which `build_table_html()` itself has no injection point for."""
    headers = list(curated.columns)
    head_html = "".join(f"<th>{_esc(h)}</th>" for h in headers)
    # the three lines of the alignment (spacer, REF protospacer, ALT protospacer) are
    # monospaced so their columns line up with each other, cell under cell
    aligned_hdrs = ("Aligned_spacer+PAM", "Aligned_protospacer+PAM_REF",
                    "Aligned_protospacer+PAM")
    maf_hdr = "AF"
    maf_missing_seen = False
    body_rows = []
    for _idx, row in curated.iterrows():
        cells = []
        for h in headers:
            val = row[h]
            if h in aligned_hdrs:
                cells.append(f"<code>{_esc(val)}</code>")
            elif h == maf_hdr:
                if val == CURATED_MISSING:
                    maf_missing_seen = True
                    cells.append("&mdash;")
                else:
                    cells.append(_esc(val))
            else:
                cells.append(_esc(val))
        body_rows.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
    footnote = ""
    if maf_missing_seen:
        footnote = f'<p class="caption">{maf_footnote(datasets)}</p>'
    table = (
        '<div class="ottable-wrap"><table class="ottable">'
        f"<thead><tr>{head_html}</tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody>"
        "</table></div>"
    )
    return table + footnote


def _combined_validation_panel_html(combined_df, hap_dirs, guide, staging_dir):
    """Section 3 (renumbered 2026-09-10 to sit right after Key graphical
    report, matching complete-search's own Summary -> Key graphical ->
    validation-panel order): ONE pooled hybrid worst-case validation panel
    spanning reconciled + paternal-private + maternal-private sites (see
    `_pooled_validation_frame()`'s docstring for why pooled, not three
    separate panels as originally built 2026-09-09). Stages the panel +
    every non-empty threshold tier as curated TSVs (with a `Site_category`
    column) under `staging_dir`; the caller folds them into the zip's
    `data/` folder and bundles the panel download into Section 4 (Downloads)
    like complete-search's own report does. Returns
    ``(validation_html, next_steps_html, staged_files, vp_or_None)`` --
    `vp` is returned too so the caller can also bundle
    `panel_top100.tsv`/build the Downloads-section link without recomputing
    the panel."""
    pooled_df, cols = _pooled_validation_frame(combined_df, hap_dirs, guide)
    if pooled_df.empty:
        return "<p class='caption'>No off-targets in this run.</p>", "", [], None
    try:
        vp = build_validation_panel(pooled_df, cols)
    except Exception as exc:  # noqa: BLE001 - never abort the whole report
        sys.stderr.write(f"generate-report: pooled validation panel unavailable: {exc}\n")
        return "<p class='caption'>Validation panel unavailable.</p>", "", [], None

    has_crispr_bulge = vp.get("has_crispr_bulge", False)
    category = pooled_df["_pv_category"]
    staged = []
    panel_name = None
    tier_links = {}

    def _stage(sub_df, base_name):
        path = os.path.join(staging_dir, base_name)
        try:
            _curated_frame_with_category(
                sub_df, cols, has_crispr_bulge, category, start_rank=1,
                pooled_df=pooled_df,
            ).to_csv(path, sep="\t", index=False)
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"generate-report: {base_name} unavailable: {exc}\n")
            return None
        staged.append((path, f"{DATA_SUBDIR}/{base_name}"))
        return base_name

    panel_df = vp.get("panel_df")
    if panel_df is not None and len(panel_df) > 0:
        fname = _stage(panel_df, PANEL_TOP100_NAME)
        if fname:
            panel_name = fname
            tier_links["panel"] = fname
    for tier in vp.get("tiers", []):
        sub = tier["df"]
        if sub is None or len(sub) == 0:
            continue
        fname = _stage(sub, tier["filename"])
        if fname:
            tier_links[tier["key"]] = fname

    n_by_cat = category.value_counts()
    panel_cats = category.loc[panel_df.index].value_counts() if panel_df is not None and len(panel_df) else {}
    breakdown_rows = "".join(
        f"<tr><td>{_esc(cat)}</td><td class='num'>{n_by_cat.get(cat, 0):,}</td>"
        f"<td class='num'>{panel_cats.get(cat, 0):,}</td></tr>"
        for cat in ("Reconciled (hg38)", "Paternal-private (non-mappable)", "Maternal-private (non-mappable)")
        if n_by_cat.get(cat, 0) or panel_cats.get(cat, 0)
    )
    intro = (
        '<p class="caption">ONE ranked panel spanning every disjoint site '
        "category (reconciled/hg38 + each haplotype's own non-mappable "
        "sites) -- not three separate panels -- so a non-mappable site "
        "(including, in this run, the guide's only perfect match) can't be "
        "missed just because it lacks an hg38 coordinate. Every row is "
        "scored on its fewest-mismatches+bulges alignment for a fair "
        "cross-category ranking; CRISPR-Bulge is real for non-mappable rows (the "
        "only CRISPR-Bulge projection the raw data carries) and blank for "
        "reconciled rows (not yet carried through reconciliation). Each "
        "row's <code>Site_category</code> column (in the table below and "
        "every bundled TSV) says which category it came from and, for a "
        "non-mappable site, points to that haplotype's own report (Section "
        "6) for native-coordinate detail.</p>"
        '<table class="thr-table" style="max-width:520px">'
        "<thead><tr><th>Site category</th><th>Total sites</th><th>In recommended panel</th></tr></thead>"
        f"<tbody>{breakdown_rows}</tbody></table>"
    )
    validation_html = intro + render_validation_panel(
        vp, panel_tsv_name=panel_name, tier_links=tier_links,
        short_links=True, show_variant_row=False,
    )
    next_steps_html = render_next_steps_box(
        vp, panel_filename=PANEL_TOP100_NAME, section_ref="Section&nbsp;3",
        show_variant_step=False,
    )
    return validation_html, next_steps_html, staged, vp


def _combined_cfd_scatter_uri(combined_df):
    """Paternal-vs-Maternal CFD scatter for sites found in both haplotypes --
    the structural analog of build_report()'s own Reference-vs-Variant CFD
    scatter (same comparison shape: how does this same site's score differ

    NOT currently used by build_combined_report() -- dropped 2026-09-09
    (decided not needed in Section 2, in favor of leading with the real
    ranked-by-score plots instead). Kept in case it's wanted again.
    across the two things being compared), redrawn in matplotlib since a
    static report has no interactive plotly. Only 'both'-origin sites plot
    meaningfully here -- a paternal_only/maternal_only site has no second
    coordinate to plot against."""
    cfd_pat_col = "CFD_score_(fewest_mm+b)_paternal"
    cfd_mat_col = "CFD_score_(fewest_mm+b)_maternal"
    if combined_df.empty or cfd_pat_col not in combined_df.columns or cfd_mat_col not in combined_df.columns:
        return None
    both = (
        combined_df[combined_df["origin"] == "both"]
        if "origin" in combined_df.columns
        else combined_df
    )
    x = pd.to_numeric(both[cfd_pat_col], errors="coerce")
    y = pd.to_numeric(both[cfd_mat_col], errors="coerce")
    valid = x.notna() & y.notna()
    if valid.sum() == 0:
        return None
    fig, ax = plt.subplots(figsize=(5.4, 5.1))
    ax.scatter(x[valid], y[valid], s=14, alpha=0.6, color="#2b6cb0")
    lim = max(1.0, float(max(x[valid].max(), y[valid].max())) * 1.05)
    ax.plot([0, lim], [0, lim], linestyle="--", color="#94a3b8", linewidth=1)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Paternal CFD score")
    ax.set_ylabel("Maternal CFD score")
    ax.set_title(f"Sites found in both haplotypes (n={int(valid.sum())})", fontsize=11)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def _nl_to_br(text) -> str:
    return _esc(text).replace("\n", "<br>")


def _combined_mmb_matrix_html(pat_grid, mat_grid, n_mm_cols, max_total_edits=None):
    """Real per-row PATERNAL/MATERNAL MM x bulge matrix -- mirrors
    render_summary_and_matrix()'s own matrix_html construction exactly (same
    `.matrix`/`.grp`/`.grp-total`/`.tot` CSS classes, same 0MM/0B highlight,
    same beyond-budget greying), with PATERNAL/MATERNAL standing in for that
    function's REFERENCE/VARIANT groups.

    Replaces the earlier reuse of `_combined_guide_summary_table_html()`
    (the live-website-style STACKED-cell table) for this exact section --
    that one also re-showed Guide/Nuclease/Specificity score, already in
    the left card (`_combined_criteria_html`), a real duplication the real
    per-haplotype report doesn't have (caught 2026-09-09). Kept as a
    genuinely real difference, not settled for style alone: a beyond-budget
    cell here shows "&mdash;" (never 0), not the real report's literal
    reconstructed value -- assembly-search's beyond-budget combinations are
    truly unreachable (guaranteed zero, no alignment could ever land there),
    unlike complete-search's own case where the greyed cell holds a REAL
    reference-reconstructed alignment for an out-of-budget variant-carrier
    row. Matching the "0 is misleading" fix already made for this same
    matrix on the live results page's own guide-summary table."""
    try:
        budget = int(max_total_edits)
    except (TypeError, ValueError):
        budget = None

    head_cells = ['<th class="grp">Origin</th>', "<th>Bulges (B)</th>", "<th>Total</th>"]
    head_cells += [f"<th>{i}MM</th>" for i in range(n_mm_cols)]
    head_html = "".join(head_cells)

    body = []
    for label, grid in (("PATERNAL", pat_grid), ("MATERNAL", mat_grid)):
        if grid is None or grid.empty:
            continue
        rows = []
        for bulge_i in range(len(grid)):
            per_mm = [
                int(grid.iloc[bulge_i, mi]) if mi < grid.shape[1] else 0
                for mi in range(n_mm_cols)
            ]
            rows.append((bulge_i, sum(per_mm), per_mm))
        grp_total = sum(r[1] for r in rows)
        first = True
        for bulge_i, total, per_mm in rows:
            cells = []
            if first:
                cells.append(
                    f'<td class="grp" rowspan="{len(rows)}">{label}'
                    f'<br><span class="grp-total">({grp_total:,})</span></td>'
                )
                first = False
            cells.append(f"<td>{bulge_i}B</td>")
            cells.append(f"<td class='tot'>{total:,}</td>")
            for mi, c in enumerate(per_mm):
                if bulge_i == 0 and mi == 0 and c > 0:
                    cells.append(f"<td style='font-weight:700;background:#fef2f2'>{c:,}</td>")
                elif budget is not None and (bulge_i + mi) > budget:
                    cells.append(
                        f"<td style='background:#f1f5f9;color:#94a3b8' "
                        f"title='{bulge_i + mi} edits &gt; max-total-edits budget {budget}: "
                        f"never searchable in this run, always 0'>&mdash;</td>"
                    )
                else:
                    cells.append(f"<td>{c:,}</td>")
            body.append("<tr>" + "".join(cells) + "</tr>")

    return (
        '<div class="matrix-wrap"><table class="matrix">'
        f"<thead><tr>{head_html}</tr></thead>"
        f"<tbody>{''.join(body)}</tbody></table></div>"
    )


def _combined_haplotype_coverage_figure_uri(summary):
    """Both haplotypes / Maternal / Paternal, each split into mapped (has an
    hg38 coordinate) vs. unmapped (no hg38 coordinate) -- ported from the
    pangenome paper figure's own proven layout
    (assembly_search/plot_paternal_maternal_reconciliation.py's
    main_stacked()), which already solved the exact label-collision problem
    the previous single 3-segment origin-split bar had: one consolidated
    annotation per bar instead of one label per segment (a narrow segment's
    label is wider than the segment itself, so per-segment labels always
    collide with their neighbor regardless of placement).

    'Both haplotypes' DOES have a real unmapped segment (2026-09-22): the
    direct haplotype-vs-haplotype alignment step (impg/minimap2) confirms
    some sites as physically the same locus on both haplotypes even though
    neither side has an hg38 coordinate (`both_haplotype_private` in
    `summary`) -- exactly the same "found on both, but non-mappable" shape
    the Paternal/Maternal bars already have, just resolved a different way
    (direct alignment instead of liftOver). A `summary` from before this
    reconciliation category existed simply has no such key, so `.get(...,
    0)` renders the old all-mapped bar unchanged -- old jobs' reports don't
    need regenerating.

    Styling deliberately matches the live results page's OWN Plotly version
    of this exact figure (`results_page.py`'s `origin_chart_block`) bar for
    bar -- legend ABOVE the plot (not below: matplotlib's default legend
    placement here used to be below, which is what a user explicitly asked
    to bring in line with the live page's already-fixed layout, 2026-09-10),
    a bold "N total" annotation with the mapped/unmapped breakdown as a
    lighter second line ONLY when there's a real non-mappable count to show
    (a bare "(542 mapped, 0 unmapped)" reads as redundant, not
    informative -- this used to always be true for "Both haplotypes"
    before `both_haplotype_private` existed; now that bar can carry a real
    unmapped count too, so it gets the breakdown line under the same
    condition as Paternal/Maternal).

    Category order is Paternal (top) / Maternal / Both haplotypes (bottom)
    -- NOT the pangenome-paper-figure's own original Both/Maternal/Paternal
    order this function started from. Real bug, caught 2026-09-10: a first
    pass matched the paper figure's convention (Both on top) and ASSUMED
    Plotly's `autorange="reversed"` on the live page would put the SAME
    category on top there too -- it does the opposite (confirmed by
    actually rendering the live page's real Plotly figure to a standalone
    HTML file and screenshotting it, not by re-reasoning about the
    parameter): the live page's real, on-screen order is Paternal top,
    Both bottom. Matching this static figure to that real rendering (not
    to the paper figure) is what "same as the live page" means here."""
    both = summary.get("both", 0)
    mat_mapped = summary.get("maternal_only", 0)
    pat_mapped = summary.get("paternal_only", 0)
    mat_unmapped = summary.get("maternal_non_mappable", 0)
    pat_unmapped = summary.get("paternal_non_mappable", 0)
    both_unmapped = summary.get("both_haplotype_private", 0)
    if both + mat_mapped + pat_mapped + mat_unmapped + pat_unmapped + both_unmapped == 0:
        return None

    mapped_color, unmapped_color = "#4C72B0", "#C44E52"
    categories = ["Paternal", "Maternal", "Both haplotypes"]
    mapped_vals = [pat_mapped, mat_mapped, both]
    unmapped_vals = [pat_unmapped, mat_unmapped, both_unmapped]

    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    max_total = max(m + u for m, u in zip(mapped_vals, unmapped_vals)) or 1
    for i, (mapped, unmapped) in enumerate(zip(mapped_vals, unmapped_vals)):
        ax.barh([i], [mapped], color=mapped_color, height=0.5)
        ax.barh([i], [unmapped], left=[mapped], color=unmapped_color, height=0.5)
        total = mapped + unmapped
        if unmapped:
            ax.text(total + max_total * 0.02, i, f"{total:,} total", va="bottom", ha="left",
                     fontsize=10, fontweight="bold")
            ax.text(total + max_total * 0.02, i, f"({mapped:,} mapped, {unmapped:,} unmapped)",
                     va="top", ha="left", fontsize=8.5, color="#718096")
        else:
            ax.text(total + max_total * 0.02, i, f"{total:,} total", va="center", ha="left",
                     fontsize=10, fontweight="bold")
    ax.set_yticks(list(range(len(categories))))
    ax.set_yticklabels(categories, fontsize=11)
    ax.set_xlim(0, max_total * 1.35)
    ax.set_ylim(2.6, -0.6)
    ax.set_xlabel("Reconciled off-target sites")
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=unmapped_color),
        plt.Rectangle((0, 0), 1, 1, facecolor=mapped_color),
    ]
    # Unmapped listed before Mapped -- matches the live page's real rendered
    # legend order (confirmed via the same standalone-HTML screenshot noted
    # above), not just this function's own trace/handle order.
    ax.legend(handles, ["Unmapped (no hg38 coordinate)", "Mapped (has hg38 coordinate)"],
              loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def _combined_guide_summary_table_html(
    guides, guide_nuclease, hap_dirs, hap_output_names, mismatches, max_total_edits=None
):
    """Static-HTML render of the SAME per-guide MM x bulge grid the live
    results page shows (load_general_target_count()/build_grid_row_cells(),
    both now shared module-level functions above) -- rendered as a real
    <table> with <br> line breaks instead of Dash's whiteSpace:pre trick,
    since a plain <td> already supports multi-line content via <br>.

    NOT currently used by build_combined_report() (superseded 2026-09-09 by
    _combined_mmb_matrix_html() for the Section-1 matrix, which doesn't
    duplicate Guide/Nuclease/Specificity already shown in the left card) --
    kept in case a future stacked-cell view is wanted elsewhere."""
    if not guides:
        return "<p>No guide summary available.</p>"
    grid_by_guide = {}
    n_mm_cols = 0
    for guide in guides:
        pat_grid = (
            load_general_target_count(hap_dirs["paternal"], hap_output_names["paternal"], guide)
            if hap_dirs.get("paternal") and hap_output_names.get("paternal")
            else None
        )
        mat_grid = (
            load_general_target_count(hap_dirs["maternal"], hap_output_names["maternal"], guide)
            if hap_dirs.get("maternal") and hap_output_names.get("maternal")
            else None
        )
        n_mm_cols = max(
            n_mm_cols,
            pat_grid.shape[1] if pat_grid is not None else 0,
            mat_grid.shape[1] if mat_grid is not None else 0,
        )
        grid_by_guide[guide] = (pat_grid, mat_grid)
    if n_mm_cols == 0:
        try:
            n_mm_cols = int(mismatches) + 1
        except (TypeError, ValueError):
            n_mm_cols = 1

    specificity = {
        hap: {
            g: (
                read_specificity_score(hap_dirs[hap], hap_output_names[hap], [g])
                if hap_dirs.get(hap) and hap_output_names.get(hap)
                else "CFD score not available"
            )
            for g in guides
        }
        for hap in ("paternal", "maternal")
    }

    mm_col_ids = [f"{i}MM" for i in range(n_mm_cols)]
    head_html = (
        "<tr><th rowspan='2'>Guide</th><th rowspan='2'>Nuclease</th>"
        "<th colspan='2'>Specificity score</th>"
        f"<th colspan='{2 + n_mm_cols}'>Off-targets for Mismatch (MM) and Bulge (B) Value</th></tr>"
        "<tr><th>Paternal</th><th>Maternal</th><th>Total</th><th># Bulges</th>"
        + "".join(f"<th>{_esc(c)}</th>" for c in mm_col_ids)
        + "</tr>"
    )
    body_rows = []
    for guide in guides:
        pat_grid, mat_grid = grid_by_guide[guide]
        cells = build_grid_row_cells(pat_grid, mat_grid, n_mm_cols, max_total_edits)
        body_rows.append(
            f"<tr><td>{_esc(guide)}</td><td>{_esc(guide_nuclease)}</td>"
            f"<td>{_esc(specificity['paternal'].get(guide, ''))}</td>"
            f"<td>{_esc(specificity['maternal'].get(guide, ''))}</td>"
            f"<td>{_nl_to_br(cells['Total'])}</td>"
            f"<td>{_nl_to_br(cells['# Bulges'])}</td>"
            + "".join(f"<td>{_nl_to_br(cells[c])}</td>" for c in mm_col_ids)
            + "</tr>"
        )
    return (
        '<div class="matrix-wrap"><table class="matrix">'
        f"<thead>{head_html}</thead><tbody>{''.join(body_rows)}</tbody></table></div>"
    )


def _build_combined_risk_card(pooled_df, pooled_cols, guide_display):
    """Off-target risk card (card_html, modal_html, note_html) for the assembly
    combined landing page, so it matches the complete-search report (which gained the
    card in 2.8.0). Scored on the pooled frame: CFD spans ALL pooled off-targets;
    CRISPR-Bulge covers the rows that carry a CB score. Reconciled (hg38) rows are scored
    on their fewest-mm+b alignment, which has NO CRISPR-Bulge projection in the raw data
    (see _pooled_validation_frame) -> their CB is NaN and drops out, so the CB card is over
    the haplotype sites that have one; a note states this and points to each haplotype's
    own report. Same 95%-recall sensitive operating point (cb_operating_point) as the
    complete-search card. Returns ("", "", "") on an empty frame or any failure -- the
    card never aborts the combined report."""
    if pooled_df is None or not len(pooled_df):
        return "", "", ""
    try:
        import risk_card as _rc
        mmb = _to_int_series(pooled_df[pooled_cols["mmb"]])
        bul = _to_int_series(pooled_df[pooled_cols["bulges"]])
        offt = mmb > 0                                             # off-targets (exclude perfect)
        # (neither score computed, as for a 5' PAM: the card says so in place of its bands)
        scored = (cfd_computed(pooled_df, pooled_cols)
                  or crispr_bulge_computed(pooled_df, pooled_cols))
        cfd_sc = (_to_float_series(
            pooled_df[pooled_cols["cfd"]])[offt & (bul <= 1)].dropna().tolist()
            if scored else None)
        cb_sc = (_to_float_series(pooled_df[pooled_cols["crispr_bulge"]])[offt].dropna().tolist()
                 if scored and "crispr_bulge" in pooled_cols else None)
        nperf = int((mmb == 0).sum())
        card, modal = _rc.render_risk_card(
            {"guide_display": guide_display, "nuclease": "", "pam": ""}, cfd_sc, cb_sc, nperf,
            no_score_note=NO_SCORE_NOTE)
        note = ""
        if card and "_pv_category" in pooled_df and \
                pooled_df["_pv_category"].astype(str).str.startswith("Reconciled").any():
            note = ('<p class="caption">For reconciled (hg38) sites, CFD is the '
                    'fewest-mismatch+bulge alignment and CRISPR-Bulge is the site&rsquo;s best '
                    'per-haplotype CRISPR-Bulge alignment (two independent views, as elsewhere in '
                    'the report); a reconciled site with no per-haplotype CRISPR-Bulge match shows '
                    '&ldquo;&ndash;&rdquo;. See each haplotype&rsquo;s own report (Section&nbsp;6) '
                    'for its full CRISPR-Bulge card.</p>')
        return card, modal, note
    except Exception as exc:  # noqa: BLE001 - never abort the whole combined report
        sys.stderr.write(f"generate-report: combined risk card unavailable: {exc}\n")
        return "", "", ""


def build_combined_report(
    combined_output,
    output_base,
    combined_tsv,
    summary,
    paternal_zip,
    maternal_zip,
    top_n=1000,
):
    """Builds ``<output_base>_combined_report.zip`` for an assembly-search run:
    a new, lightweight combined-haplotype landing page (front page, per the
    "combined up front, paternal/maternal behind a click" design) plus the
    two ALREADY-EXISTING, already-correct per-haplotype ``report.zip``
    contents folded in unmodified under ``paternal/``/``maternal/``
    subfolders -- no new report-generation logic for the two haplotype
    views themselves, only the combined summary is new. Each haplotype's
    own internal ``data/<file>`` links stay correct unmodified, since
    they're relative to that haplotype's own ``report.html`` location
    (now ``paternal/report.html`` / ``maternal/report.html``).

    report.html carries no external ``<link>`` and only build_report()'s own
    single self-contained modal-toggle ``<script>`` (same constraint) --
    navigation between the combined/paternal/maternal views is plain
    ``<a href>`` links, not JS-driven tabs.

    Parameters
    ----------
    combined_output : str
        The assembly-search job's ``<output_base>_combined`` directory;
        the output ZIP is written here.
    output_base : str
        The run's ``--output`` value.
    combined_tsv : str
        Path to the already-written ``<output_base>_combined_hg38.tsv``.
    summary : dict
        The summary dict `reconcile_haplotypes()` returns (both/
        paternal_only/maternal_only/paternal_non_mappable/
        maternal_non_mappable counts).
    paternal_zip, maternal_zip : str
        Paths to that haplotype's own already-built ``<name>_report.zip``
        (built automatically by its underlying complete-search run).
        A missing file is skipped, not an error -- the combined report
        still gets written with a note instead of that haplotype's link.

    Returns
    -------
    str
        Absolute path to the written combined-report ZIP.
    """
    hap_links = []
    for label, prefix, hap_zip in (
        ("Paternal", "paternal", paternal_zip),
        ("Maternal", "maternal", maternal_zip),
    ):
        if hap_zip and os.path.isfile(hap_zip):
            hap_links.append(f'<a class="download" href="{prefix}/report.html">{label} haplotype report &rarr;</a>')
        else:
            hap_links.append(f"{label} haplotype report: not available")
    hap_links_html = "<br>\n  ".join(hap_links)

    combined_tsv_gz_name = f"{os.path.basename(combined_tsv)}.gz"
    top_tsv_name = f"{output_base}_combined_top{top_n}.tsv"

    # Same logo/background-tile treatment as build_report()'s own header
    # (:2817-2828) -- reused verbatim via the same asset helper, not
    # reimplemented.
    logo_uri = _asset_data_uri("crisprme-logo.svg") or _asset_data_uri("crisprme-logo.png")
    bg_uri = _asset_data_uri("crisprme_bg_report.jpg") or _asset_data_uri("crisprme_bg_tile.png")
    logo_html = f'<img class="logo" src="{logo_uri}" alt="CRISPRme+ logo">' if logo_uri else ""
    bg_style = (
        f"<style>body {{ background-image: url('{bg_uri}');"
        f" background-repeat: repeat; background-size: 640px 640px; }}</style>"
        if bg_uri else ""
    )

    try:
        # low_memory=False: infer each column's dtype over the WHOLE file rather than
        # per chunk. Without it a real assembly-search run (HG01255, 272,008 rows)
        # printed a DtypeWarning naming seven columns onto the user's console at the
        # end of a three-hour job -- alarming, and about nothing: the columns hold
        # mixed types because some sites have no hg38 equivalent, which is the file's
        # whole point. Whole-file inference is also the more correct of the two.
        combined_df = pd.read_csv(combined_tsv, sep="\t", low_memory=False)
    except (OSError, pd.errors.ParserError):
        combined_df = pd.DataFrame()

    # Run parameters + per-haplotype dirs/names, read from the combined job's
    # own .Params.txt (written by submit_assembly_search_job / assembly_search()
    # itself) -- same fields the live results page already reads.
    run_params = {}
    params_path = os.path.join(combined_output, ".Params.txt")
    if os.path.isfile(params_path):
        with open(params_path) as fh:
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 3:
                    run_params[fields[1]] = fields[2]
    results_dir_parent = os.path.dirname(os.path.normpath(combined_output))
    hap_output_names = {
        "paternal": run_params.get("Paternal_dir", ""),
        "maternal": run_params.get("Maternal_dir", ""),
    }
    hap_dirs = {
        hap: os.path.join(results_dir_parent, name) if name else ""
        for hap, name in hap_output_names.items()
    }

    # Nuclease name + Max_total_edits: each haplotype's own .Params.txt is
    # complete-search's native 2-column format (key\tvalue), NOT the
    # combined job's own 3-column format parsed above -- same distinction
    # results_page.py's result_page_assembly() already makes. Both
    # haplotypes are run with the same mm/bDNA/bRNA/max-total-edits by
    # construction (assembly_search() passes one set of values to both
    # _run_haplotype_search() calls), so paternal's own file is
    # representative; fall back to maternal's if paternal's is missing.
    guide_nuclease = "?"
    for hap in ("paternal", "maternal"):
        hap_params_path = os.path.join(hap_dirs.get(hap, ""), ".Params.txt")
        hap_params = _read_kv_sidecar(hap_params_path)
        if hap_params:
            guide_nuclease = hap_params.get("Nuclease", guide_nuclease)
            if "Max_total_edits" in hap_params:
                run_params.setdefault("Max_total_edits", hap_params["Max_total_edits"])
            break

    guides = []
    for col in ("Spacer+PAM_paternal", "Spacer+PAM_maternal"):
        if col in combined_df.columns:
            for g in combined_df[col].dropna().unique():
                if g not in guides:
                    guides.append(g)

    try:
        _max_total_edits_int = int(run_params.get("Max_total_edits"))
    except (TypeError, ValueError):
        _max_total_edits_int = None
    _guide0 = guides[0] if guides else ""
    _pat_grid = (
        load_general_target_count(hap_dirs["paternal"], hap_output_names["paternal"], _guide0)
        if hap_dirs.get("paternal") and hap_output_names.get("paternal") and _guide0
        else None
    )
    _mat_grid = (
        load_general_target_count(hap_dirs["maternal"], hap_output_names["maternal"], _guide0)
        if hap_dirs.get("maternal") and hap_output_names.get("maternal") and _guide0
        else None
    )
    _n_mm_cols = max(
        _pat_grid.shape[1] if _pat_grid is not None else 0,
        _mat_grid.shape[1] if _mat_grid is not None else 0,
    )
    if _n_mm_cols == 0:
        try:
            _n_mm_cols = int(run_params.get("Mismatches", 0)) + 1
        except (TypeError, ValueError):
            _n_mm_cols = 1
    mmb_matrix_html = _combined_mmb_matrix_html(_pat_grid, _mat_grid, _n_mm_cols, _max_total_edits_int)
    run_params.setdefault("Nuclease", guide_nuclease)
    _spec = {
        hap: (
            read_specificity_score(hap_dirs[hap], hap_output_names[hap], guides)
            if hap_dirs.get(hap) and hap_output_names.get(hap) and guides
            else "n/a"
        )
        for hap in ("paternal", "maternal")
    }
    criteria_html = _combined_criteria_html(
        run_params, guide=guides[0] if guides else None, specificity=_spec, coverage=summary,
    )
    ranked_score_images_html = _combined_ranked_score_images_html(
        hap_dirs, hap_output_names, guides[0] if guides else ""
    )
    perfect_banner = _combined_perfect_match_banner(
        combined_df, hap_dirs=hap_dirs, guide=guides[0] if guides else None
    )
    # 2026-09-09: swapped the single 3-segment origin-split bar (whose
    # per-segment labels collided whenever a segment was narrow -- e.g.
    # "Paternal-only (12)" is wider than its own sliver of the bar) for the
    # mapped/unmapped haplotype-coverage figure already proven out in the
    # pangenome paper figure -- see _combined_haplotype_coverage_figure_uri's
    # own docstring. The paternal-vs-maternal CFD scatter is dropped
    # entirely (not replaced) -- decided not needed here.
    coverage_figure_uri = _combined_haplotype_coverage_figure_uri(summary)
    coverage_figure_html = (
        f'<div class="plot"><img alt="Haplotype coverage: mapped vs unmapped" src="{coverage_figure_uri}"></div>'
        if coverage_figure_uri else ""
    )
    legend_html = build_score_legend_html()
    footer_html = build_footer({}, _package_version(), os.path.basename(combined_tsv))

    # Section 3: ONE pooled hybrid worst-case validation panel (reconciled +
    # paternal-private + maternal-private, see _pooled_validation_frame()'s
    # docstring). Staged TSVs are written to a temp dir and folded into the
    # zip's data/ folder below; the staging dir is removed in a finally
    # block once the zip is written. `pooled_vp` is reused for the pooled
    # Top-1000 table (Section 5) so the panel and the ranked table are built
    # from the exact same pooled/scored frame, not recomputed twice.
    # Curation set up BEFORE anything is exported. Two reasons it belongs here
    # rather than after the panel below:
    #
    #  * these are module globals that build_report() assigns per run, and the web
    #    server is one long-lived process serving both run types -- so an assembly
    #    report rendered after a complete-search report would otherwise reuse that
    #    run's flags (a --no-maf complete-search dropping MAF from the next
    #    assembly report, say);
    #  * the validation panel below STAGES most of the zip's exported TSVs.
    #    Setting these after it ran left those exports curated by whatever flags
    #    happened to be lying around: they kept the variant-only columns this run
    #    cannot populate while top1000.tsv correctly dropped them, so one zip
    #    carried four different schemas.
    global _DROP_MAF, _HAS_VARIANTS, _DROP_KINDS, _PRESENT_ANN_KINDS
    global _ASSEMBLY_EXTRA_ACTIVE, _PER_SAMPLE
    _DROP_MAF = False
    _PER_SAMPLE = False           # assembly/combined = an individual's own haplotypes,
                                  # not a variant panel -> population-level cell labels
    _HAS_VARIANTS = None          # keep Observed, as this path always has
    _DROP_KINDS = _NO_VARIANT_KINDS
    _PRESENT_ANN_KINDS = set()    # nothing until the pooled frame proves otherwise
    _ASSEMBLY_EXTRA_ACTIVE = []
    # Built once, here, and reused by the panel's exports AND the Top-1000 table
    # below, so every table in the zip is curated from one schema.
    _pooled_df, _pooled_cols = _pooled_validation_frame(
        combined_df, hap_dirs, guides[0] if guides else None
    )
    if len(_pooled_df):
        # which annotation screens this run actually carries (see
        # _pooled_validation_frame's own note on why an unmapped kind is dropped)
        _PRESENT_ANN_KINDS = {k for k in _ANNOTATION_KINDS if k in _pooled_cols}
        _ASSEMBLY_EXTRA_ACTIVE = _decide_assembly_extra_columns(_pooled_df)

    # OFF-TARGET RISK card for the combined landing page (consistency with the
    # complete-search report, which carries it since 2.8.0). See _build_combined_risk_card.
    combined_risk_card_html, combined_risk_modal_html, combined_risk_note_html = (
        _build_combined_risk_card(_pooled_df, _pooled_cols,
                                  guides[0] if guides else output_base)
    )

    _panel_staging_dir = tempfile.mkdtemp(prefix="crisprme_combined_panel_")
    try:
        validation_html, next_steps_html, _staged_panel_files, pooled_vp = _combined_validation_panel_html(
            combined_df, hap_dirs, guides[0] if guides else None, _panel_staging_dir
        )
    except Exception as exc:  # noqa: BLE001 - never abort the whole report
        sys.stderr.write(f"generate-report: combined validation panel unavailable: {exc}\n")
        validation_html, next_steps_html, _staged_panel_files, pooled_vp = (
            "<p>Validation panel unavailable.</p>", "", [], None
        )

    # Section 4 (Downloads): the pooled panel + per-threshold tier links,
    # mirroring complete-search's own Section 5 exactly (panel_download +
    # tier_download_html). Built from the SAME staged-file list Section 3
    # already produced -- no recomputation, just re-deriving display
    # labels/filenames from `_staged_panel_files`'s arcnames.
    _staged_by_arcname = {os.path.basename(arc): local for local, arc in _staged_panel_files}
    panel_download_html = ""
    if PANEL_TOP100_NAME in _staged_by_arcname:
        _panel_n = pooled_vp.get("panel_size", 0) if pooled_vp else 0
        panel_download_html = (
            f'\n  <a class="download" href="{_dl_href(PANEL_TOP100_NAME)}" download>'
            f"Recommended hybrid panel, all categories (TSV, {_panel_n:,} sites)</a>"
        )
    # Real descriptive labels ("CFD >= 0.5 (5)"), not bare filenames -- same
    # label text real complete-search's own Section 5 tier_downloads uses
    # (build_report()'s own `label = f"{tier['label']...} ({len(sub):,})"`),
    # built from `pooled_vp["tiers"]`'s real label+row-count rather than
    # re-derived from the staged filename (2026-09-10, a user asked for
    # this after the buttons showed literal filenames like "cfd_ge_0.50.tsv").
    tier_download_links = ""
    if pooled_vp:
        _tier_links_list = []
        for tier in pooled_vp.get("tiers", []):
            fname = tier["filename"]
            if fname not in _staged_by_arcname:
                continue  # empty tier, never staged
            label = tier["label"].replace("&ge;", ">=").replace("&le;", "<=")
            _tier_links_list.append(
                f'\n  <a class="download" href="{_dl_href(fname)}" download>'
                f"{_esc(label)} ({len(tier['df']):,})</a>"
            )
        tier_download_links = "".join(_tier_links_list)
    tier_downloads_html = f'\n<p class="tier-downloads">{tier_download_links}\n</p>' if tier_download_links else ""

    # Section 5: pooled Top-1000 (reconciled + both private sets), standard
    # curated columns + Site_category -- real complete-search's own
    # select_top()/select_top_crispr_bulge() + build_curated_frame(), unmodified,
    # on the same pooled frame the validation panel used (2026-09-10, was
    # previously a reconciled-only paternal/maternal side-by-side table --
    # see _combined_curated_top_df()'s docstring).
    top1000_html = "<p>No off-targets to show.</p>"
    top1000_crispr_bulge_html = ""
    _top1000_curated_for_tsv = None
    if pooled_vp is not None:
        _has_crispr_bulge = pooled_vp.get("has_crispr_bulge", False)
        _category = _pooled_df["_pv_category"]
        top_df = select_top(_pooled_df, _pooled_cols, n=top_n)
        if len(top_df):
            _top1000_curated_for_tsv = _curated_frame_with_category(
                top_df, _pooled_cols, _has_crispr_bulge, _category, start_rank=1,
                pooled_df=_pooled_df,
            )
            top1000_html = _render_curated_table_html(_top1000_curated_for_tsv)
        if _has_crispr_bulge:
            top_crispr_bulge_df = select_top_crispr_bulge(_pooled_df, _pooled_cols, n=top_n)
            if len(top_crispr_bulge_df):
                top1000_crispr_bulge_html = (
                    f'<h3 style="margin:1.2em 0 0.3em 0">Ranked by {scorer_label()} score</h3>'
                    + _render_curated_table_html(
                        _curated_frame_with_category(
                            top_crispr_bulge_df, _pooled_cols, _has_crispr_bulge, _category,
                            start_rank=1, pooled_df=_pooled_df,
                        )
                    )
                )
    # select_top leaves out the sites with mm+b <= 1: say so, and where they are
    top_exclusion_html = ""
    if pooled_vp is not None:
        _mmb_le_1_name = _tier_filename("mmb_1")
        top_exclusion_html = top_exclusion_note(
            _pooled_df, _pooled_cols,
            ("these tables" if top1000_crispr_bulge_html else "this table")
            + f" or the <code>{_esc(top_tsv_name)}</code> download",
            PANEL_TOP100_NAME if PANEL_TOP100_NAME in _staged_by_arcname else None,
            panel_section=3,
            mmb_le_1_name=_mmb_le_1_name if _mmb_le_1_name in _staged_by_arcname else None,
        )

    combined_html = f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(output_base)} CRISPRme+ personal assembly report</title>
<style>{_CSS}</style>
{bg_style}
</head><body>
<div class="page">

<div class="report-header">
{logo_html}
<div class="titles">
<h1>Personal assembly off-target report</h1>
<p class="subtitle">CRISPRme+ &mdash; reconciled paternal/maternal
off-target prediction, mapped to hg38</p>
</div>
</div>

<h2>1. Summary</h2>
<div class="summary-grid">
  {criteria_html}
  <div class="matrix-card">
    <div class="matrix-title">On-target(s) and Putative Off-targets by Mismatch (MM) and Bulge (B)</div>
    {mmb_matrix_html}
    <p class="caption">Each cell counts <strong>distinct putative off-target sites</strong>,
    grouped by mismatch count and bulge size. Paternal and Maternal are two
    <strong>independent</strong> searches (not a reference-vs-variant split &mdash; there's
    no VCF here) &mdash; a site present in both haplotypes is counted once in each.
    The <strong>0&nbsp;Mismatches / 0&nbsp;Bulges</strong> entry holds the guide&rsquo;s
    <strong>perfect genomic match(es)</strong> in that haplotype &mdash; the candidate
    on-target(s) (the intended on-target cannot be told from a perfect-match off-target
    by sequence alone).</p>
  </div>
</div>
{perfect_banner}
{combined_risk_card_html}
{combined_risk_note_html}
<p class="caption">Non-mappable sites have no hg38 equivalent &mdash; invisible
to any reference-based search. Their per-site detail (in that haplotype's
own assembly coordinates) is in that haplotype's own report, linked below.
There is no "Reference vs population origin" section here (unlike the
per-haplotype reports) -- assembly-search takes no VCF/variant panel, so
there's no population/superpopulation data to break down.</p>

<h2>2. Key graphical report</h2>
{ranked_score_images_html}
<h3>Haplotype coverage</h3>
<p class="caption">How many reconciled off-target sites are found in both
haplotypes vs. only one, and how much of each is even representable in hg38
coordinates ("mapped") vs. sitting in haplotype-specific sequence with no
hg38 address at all ("unmapped").</p>
<div style="display:flex;flex-wrap:wrap;gap:1.5em;align-items:flex-start">
{coverage_figure_html}
</div>

<h2>3. Recommended validation panel</h2>
{validation_html}
{next_steps_html}

<h2>4. Downloads</h2>
<p>
  <a class="download" href="{_dl_href(combined_tsv_gz_name)}" download>Complete reconciled off-targets, both haplotypes (all columns, TSV gzip)</a>
  <a class="download" href="{_dl_href(top_tsv_name)}" download>Top-{top_n} off-targets, all categories (curated TSV)</a>{panel_download_html}
</p>{tier_downloads_html}
<p class="caption">All files are bundled alongside this HTML in the same ZIP;
the links resolve after unzipping on any machine. The top-{top_n} TSV, the
recommended panel, and the per-threshold subsets share the SAME curated,
readable columns (plus a <code>Site_category</code> column) as the tables in
this report; the complete reconciled results (all columns, mappable sites
only) stay as the raw <code>{_esc(combined_tsv_gz_name)}</code>. Per-haplotype
non-mappable sites' full raw columns are in that haplotype's own bundled
report (Section 6) instead.</p>

<p class="caption" style="border-left:4px solid #2b6cb0;padding-left:0.7em;background:#eef6ff">
<strong>Need more detail?</strong> The live CRISPRme+ results page for this job
has interactive sorting/filtering by site category and genomic region (the
"Custom Ranking" tab) beyond what this static report shows.</p>

<h2>5. Top {top_n} putative off-targets, all categories</h2>
<p class="caption">Ranked by CFD score across every disjoint site category
(reconciled/hg38 + each haplotype's own non-mappable sites) -- not
reconciled-only -- same pooled frame as the validation panel above, tagged
with <code>Site_category</code>.</p>
{top_exclusion_html}
<h3 style="margin:0.6em 0 0.3em 0">Ranked by CFD score</h3>
{top1000_html}
{top1000_crispr_bulge_html}

<h2>6. Per-haplotype detail</h2>
<p>Each haplotype was searched independently before reconciliation; its own
full off-target report (identical to what a plain complete-search run on
that genome alone would produce) is bundled alongside this one:</p>
<p>
  {hap_links_html}
</p>
<p class="caption">If a link above says the file can't be found: this zip
must be fully extracted to a real folder first (right-click &rarr; Extract
All&hellip;, then open <code>report.html</code> from THAT folder). Opening
<code>report.html</code> directly from inside the still-zipped archive (e.g.
double-clicking it in Windows Explorer's zip preview, or an email/Teams
attachment viewer) only extracts that one file to a temporary location --
the <code>paternal/</code> and <code>maternal/</code> folders these links
point to were never extracted alongside it, so the link 404s even though
the zip itself is intact.</p>

<h2>7. Legend &mdash; scores, columns &amp; annotations</h2>
{legend_html}

{footer_html}

</div>
{combined_risk_modal_html}
</body></html>
"""

    import zipfile

    out_zip = os.path.join(combined_output, f"{output_base}_combined_report.zip")
    if os.path.exists(out_zip):
        os.remove(out_zip)
    try:
        with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("report.html", combined_html)
            with open(combined_tsv, "rb") as fh:
                zf.writestr(f"{DATA_SUBDIR}/{combined_tsv_gz_name}", gzip.compress(fh.read()))
            if _top1000_curated_for_tsv is not None:
                zf.writestr(
                    f"{DATA_SUBDIR}/{top_tsv_name}",
                    _top1000_curated_for_tsv.to_csv(sep="\t", index=False),
                )
            for local_path, arcname in _staged_panel_files:
                zf.write(local_path, arcname)
            for prefix, hap_zip in (("paternal", paternal_zip), ("maternal", maternal_zip)):
                if not hap_zip or not os.path.isfile(hap_zip):
                    continue
                with zipfile.ZipFile(hap_zip, "r") as hz:
                    for name in hz.namelist():
                        zf.writestr(f"{prefix}/{name}", hz.read(name))
    finally:
        shutil.rmtree(_panel_staging_dir, ignore_errors=True)
    return out_zip


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _build_arg_parser():
    parser = argparse.ArgumentParser(
        prog="generate-report",
        description="Build a self-contained, shareable CRISPRme off-target report ZIP.",
    )
    parser.add_argument(
        "--result-dir",
        help="CRISPRme result folder (Results/<jobid>). The TSV, .Params.txt, "
        ".version.txt and default output location are resolved from here.",
    )
    parser.add_argument(
        "--integrated-results",
        dest="integrated_results",
        help="Explicit integrated_results TSV (.tsv or .tsv.gz). Required if "
        "--result-dir has no discoverable TSV.",
    )
    parser.add_argument(
        "--samplesID-dir",
        dest="samplesid_dir",
        help="Directory of samplesID files for the superpopulation plot "
        "(auto-detected when omitted).",
    )
    parser.add_argument(
        "--output",
        "--out",
        dest="output",
        help="Output ZIP path (default: <result-dir>/<jobid>_report.zip).",
    )
    parser.add_argument(
        "--no-maf",
        dest="no_maf",
        action="store_true",
        help="Omit the AF column entirely (table, every download, and the "
        "observed-haplotypes companion) -- use when allele frequencies are not yet "
        "finalized so a frequency column would mislead. The FLAG keeps its old name; "
        "the COLUMN it drops was renamed MAF -> AF in 2.10.2.",
    )
    parser.add_argument(
        "--report-full",
        dest="report_full",
        action="store_true",
        help="Build the full (non-slim) report: in addition to the human-facing "
        "layer, bundle the heavy redundant data (complete integrated_results.tsv.gz, "
        "raw snp_snp_cooc.tsv.gz, the variant_created per-tier table, and the "
        "high_variant_density_regions.bed.gz) for a fully self-contained archive.",
    )
    return parser


def main(argv=None):
    parser = _build_arg_parser()
    args = parser.parse_args(argv)
    if not args.result_dir and not args.integrated_results:
        parser.error("provide --result-dir or --integrated-results")
    out = build_report(
        result_dir=args.result_dir,
        integrated_tsv=args.integrated_results,
        out_zip=args.output,
        samplesid_dir=args.samplesid_dir,
        drop_maf=args.no_maf,
        report_full=args.report_full,
    )
    sys.stdout.write(f"Report written: {out}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
