#!/usr/bin/env python

# dash-bootstrap-components' sdist drops a pyproject.toml directly into
# site-packages/, which Biopython's Bio/__init__.py misreads as "importing from a
# source tree" and warns about at import -- a harmless false positive. The Docker
# image strips that stray file (see Dockerfile); conda/source installs may still
# carry it, so silence that one message before importing Bio so a clean
# `crisprme.py --version` (etc.) doesn't print a spurious BiopythonWarning.
import warnings as _warnings
_warnings.filterwarnings(
    "ignore", message=r".*importing Biopython from inside the source tree.*"
)

from concurrent.futures.process import BrokenProcessPool as _BrokenProcessPool
from typing import List, NoReturn, Tuple
from Bio.Seq import Seq

import subprocess
import itertools
import pathlib
import shutil
import sys
import contextlib
import os
import re
import difflib


version = "2.10.3"  # CRISPRme version
__version__ = version

script_path = os.path.dirname(os.path.abspath(__file__))
origin_path = os.path.dirname(os.path.abspath(__file__))
# path where this file is located
# origin_path = os.path.dirname(os.path.realpath(__file__))
# conda path
conda_path = "opt/crisprme/PostProcess/"
# path corrected to use with conda.
# crisprme.py ships as a COPY in <prefix>/bin AND under <prefix>/opt/crisprme (and
# a source checkout keeps it at the repo root). The bin copy reaches the PostProcess
# modules via <prefix>/opt/crisprme/PostProcess (strip the "bin" suffix); the opt
# copy and a source checkout have PostProcess as a DIRECT sibling. The old
# `script_path[:-3]` hard-stripped 3 chars assuming "bin", so when crisprme.py was
# invoked from its opt/ copy (e.g. the web assembly-search job, which runs
# `<python> <prefix>/opt/crisprme/crisprme.py assembly-search ...`) it stripped "rme"
# and produced a garbage path -> `from validate_inputs import ...` at import time
# raised ModuleNotFoundError and every web-submitted assembly-search failed. Detect
# the layout so the import works from either copy.
if os.path.isdir(os.path.join(origin_path, "PostProcess")):
    corrected_origin_path = os.path.join(origin_path, "PostProcess") + os.sep
    corrected_web_path = origin_path + os.sep
else:
    corrected_origin_path = origin_path[:-3] + conda_path
    corrected_web_path = f"{origin_path[:-3]}/opt/crisprme/"
# corrected_web_path = os.getcwd()

script_path = corrected_origin_path
current_working_directory = f"{os.getcwd()}/"
# script_path = corrected_web_path+"/PostProcess/"

input_args = sys.argv

# Hugging Face Hub logs at error level only, as the Docker image sets it (Dockerfile):
# on a source or Bioconda install every anonymous download of the public data said
# "You are sending unauthenticated requests to the HF Hub" (install P10). Before any
# module that imports huggingface_hub, which reads it then; a value set stays.
os.environ.setdefault("HF_HUB_VERBOSITY", "error")


def _show_help(printer, asked_for):
    """Print a help text the way the shell expects, or the way a usage error does.

    EVERY help printer here writes to stderr and exits 1, because every one of them was
    written for the case where help is shown BECAUSE something was wrong -- no arguments,
    a missing mandatory flag. That is correct for a usage error. It is wrong when the user
    typed --help: `crisprme.py --help | less` showed nothing (it was on stderr) and
    `crisprme.py --help && next-thing` never ran the next thing (exit 1). Measured on the
    published 2.10.3 image: the top level and 14 of 17 subcommands exited 1 on --help.

    So: asked for -> stdout, exit 0. Shown because of an error -> stderr, exit 1, which is
    what a bare `crisprme.py` still does and what the README documents it doing.
    """
    if not asked_for:
        printer()                       # stderr + sys.exit(1), unchanged
        raise SystemExit(1)             # in case a printer ever forgets to exit
    try:
        with contextlib.redirect_stderr(sys.stdout):
            printer()
    except SystemExit:
        pass
    raise SystemExit(0)


def _interrupted(exc_type, exc, tb, _default=sys.excepthook) -> None:
    """Ends a command a Ctrl-C stopped with one line on stderr, not a KeyboardInterrupt
    traceback (install P6), naming for complete-search the folder the run wrote into; the
    run still ends by SIGINT, as Python ends one after this hook, so a shell sees 130.
    Every other exception goes to Python's own hook."""
    if not issubclass(exc_type, KeyboardInterrupt):
        _default(exc_type, exc, tb)
        return
    command = input_args[1] if len(input_args) > 1 else "crisprme.py"
    where = ""
    if command == "complete-search" and "--output" in input_args[:-1]:
        folder = os.path.join(current_working_directory, "Results",
                              input_args[input_args.index("--output") + 1])
        if os.path.isdir(folder):
            where = f": what it wrote is in {folder}"
    sys.stderr.write(f"\ncrisprme.py {command} interrupted (Ctrl-C){where}\n")


if __name__ == "__main__":  # (run as the command, not loaded by a test)
    sys.excepthook = _interrupted

if "--debug" in input_args:
    print("DEBUG MODE")
    # --debug keeps the PostProcess/ resolved above, beside the crisprme.py that runs (a
    # source checkout's own, run from it or not). Up to 2.10.0 it took the working
    # directory's PostProcess/ whenever there was one, and loaded its memory_check.py at
    # once (below): a folder another member of the data folder's group put there (a umask
    # of 002 lets them) ran as the user (2.10.0, the review of lane S, round 4).

# Load the non-fatal low-memory warning from the PostProcess directory by
# explicit file path: crisprme.py is installed in bin/, so PostProcess is not
# importable as a package, and crisprme.py otherwise shells out rather than
# importing PostProcess modules. Never let this optional check break startup.
import importlib.util as _ilu

try:
    _mc_spec = _ilu.spec_from_file_location(
        "memory_check", os.path.join(script_path, "memory_check.py")
    )
    _mc_mod = _ilu.module_from_spec(_mc_spec)
    _mc_spec.loader.exec_module(_mc_mod)
    warn_low_memory = _mc_mod.warn_low_memory
except Exception:  # pragma: no cover - defensive; memory check is optional
    def warn_low_memory(*args, **kwargs):
        return None


def _configure_tmpdir() -> None:
    """Make ``$CRISPRME_TMPDIR`` the single knob for ALL temporary files, so a small
    or full ``/tmp`` (common on HPC and inside containers, where ``/tmp`` is often a
    tiny tmpfs) never breaks a run.

    When ``$CRISPRME_TMPDIR`` is set, the directory is created if missing and, when
    writable, exported as ``$TMPDIR`` -- which is honored by Python's ``tempfile`` AND
    by the child processes the pipeline spawns (``sort-bed``, ``bcftools``, ``bgzip``,
    the per-chromosome workers) -- and set as ``tempfile.tempdir``. Unset leaves the
    standard behavior (``$TMPDIR`` or ``/tmp``). Invalid value -> warn and fall back.
    """
    d = os.environ.get("CRISPRME_TMPDIR")
    if not d:
        return
    try:
        os.makedirs(d, exist_ok=True)
    except OSError:
        pass
    if os.path.isdir(d) and os.access(d, os.W_OK):
        os.environ["TMPDIR"] = d
        import tempfile
        tempfile.tempdir = d
    else:
        sys.stderr.write(
            f"WARNING: CRISPRME_TMPDIR={d!r} is not a writable directory; "
            "falling back to the default temp location ($TMPDIR or /tmp)\n"
        )


def _can_write_folder(path: str) -> bool:
    """Whether ``path`` is a folder this user can write in, or one it can make: the
    nearest part of it that is there is a folder it can write in."""
    while not os.path.lexists(path):
        parent = os.path.dirname(path)
        if parent == path:
            return False
        path = parent
    return os.path.isdir(path) and os.access(path, os.W_OK | os.X_OK)


def _configure_mplconfigdir() -> None:
    """Give matplotlib a writable folder for its configuration and font cache when the
    home cannot hold them, before any command runs (every step it starts inherits it).

    matplotlib keeps them in ~/.config/matplotlib and ~/.cache/matplotlib ($XDG_CONFIG_HOME
    and $XDG_CACHE_HOME; ~/.matplotlib on macOS). With a home it cannot write in (apptainer
    --no-home, or --home on a read-only folder; docker --read-only), every command printed
    on stderr that matplotlib had made a temporary folder ("... is not a writable directory",
    "Matplotlib created a temporary cache directory ..."), as crisprme.py imports it (through
    generate_report), and the fc-list its font-cache build runs printed "Fontconfig error: No
    writable cache directories" ($XDG_CACHE_HOME/fontconfig is the one it can write). The
    steps a command starts stayed silent only because matplotlib passes them its folder
    ($MPLCONFIGDIR); a step's stderr is its error log, which fails the step when not empty.
    Then, with $MPLCONFIGDIR unset, $MPLCONFIGDIR is a temporary folder (in $CRISPRME_TMPDIR
    when set: _configure_tmpdir comes first), removed when crisprme.py exits, and so is
    $XDG_CACHE_HOME, when unset, if the home's ~/.cache cannot be written either; Hugging
    Face's folder ($HF_HOME, $XDG_CACHE_HOME/huggingface when unset), where `hf auth login`
    saves a login, then stays ~/.cache/huggingface, as the temporary $XDG_CACHE_HOME hid a
    login saved there from publish-index and a download. A writable home, or $MPLCONFIGDIR
    set, is left as it is.
    """
    if os.environ.get("MPLCONFIGDIR"):
        return
    home = os.path.expanduser("~")
    if sys.platform.startswith(("linux", "freebsd")):
        folders = [
            os.path.join(os.environ.get("XDG_CONFIG_HOME") or os.path.join(home, ".config"),
                         "matplotlib"),
            os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.join(home, ".cache"),
                         "matplotlib"),
        ]
    else:
        folders = [os.path.join(home, ".matplotlib")]
    if all(_can_write_folder(folder) for folder in folders):
        return
    import atexit
    import tempfile
    try:
        folder = tempfile.mkdtemp(prefix="crisprme-matplotlib-")
    except OSError:
        return  # no temporary folder either: matplotlib says so itself
    os.environ["MPLCONFIGDIR"] = folder
    if not os.environ.get("XDG_CACHE_HOME") and not _can_write_folder(os.path.join(home, ".cache")):
        os.environ.setdefault("HF_HOME", os.path.join(home, ".cache", "huggingface"))
        os.environ["XDG_CACHE_HOME"] = folder  # (fontconfig's cache, the font-cache build's)
    atexit.register(shutil.rmtree, folder, ignore_errors=True)


# Before any command runs, and before the PostProcess modules are imported: generate_report,
# imported below, imports matplotlib, which finds its folders when it is imported.
_configure_tmpdir()  # honor $CRISPRME_TMPDIR for all temp before any command runs
_configure_mplconfigdir()  # a writable folder for matplotlib, when the home is not one

sys.path.insert(0, script_path)
from validate_inputs import run_lightweight, run_full, resolve_vcf_dataset_dirs, _vcf_header_samples  # noqa: E402
from crisprme_hf import (  # noqa: E402  (huggingface_hub imported lazily inside)
    download_component,
    download_genotype_oracle,
    download_indel_genotypes,
    publish_index,
    resolve_repo,
    synthesize_combined_samplesid,
    DEFAULT_HF_REPO,
    FORMAT2_HF_REPO,
    GENERAL_INDEX_HF_REPO,
)
from utils import download_reference_genome  # noqa: E402
from assembly_reconcile import reconcile_haplotypes, check_liftover_available, check_impg_available, haplotype_search_complete, clean_incomplete_haplotype_output, haplotype_params_match, HAPLOTYPE_ALIGNMENTS_DIRNAME, write_combined_params_file, write_combined_guides_file, haplotype_genome_view, clear_stale_haplotype_indexes, stamp_built_haplotype_indexes, stamp_index_source, foreign_index_sources, haplotype_search_name, unrecorded_index_dirs, haplotype_genome_source, record_haplotype_source, haplotype_source_matches  # noqa: E402
from generate_report import build_combined_report  # noqa: E402
from assembly_annotate import add_annotation_column, add_closest_gene_columns  # noqa: E402
import personal_assembly  # noqa: E402  (personal-assembly folder+metadata layout)
import index_fit  # noqa: E402  (which guide lengths an index can answer)
import genome_in_use  # noqa: E402  (what is built on a genome's name)
import index_coverage  # noqa: E402  (whether an index holds every chromosome)
import prune_flank  # noqa: E402  (an all-N index built before the N-flank fix)
import indel_window  # noqa: E402  (the fake-indel windows an enrichment wrote)

cicd_test = False
if "--ci-cd-test" in input_args:
    cicd_test = True

VALID_CHARS = {
    "a",
    "A",
    "t",
    "T",
    "c",
    "C",
    "g",
    "G",
    "R",
    "Y",
    "S",
    "W",
    "K",
    "M",
    "B",
    "D",
    "H",
    "V",
    "r",
    "y",
    "s",
    "w",
    "k",
    "m",
    "b",
    "d",
    "h",
    "v",
}

CRISPRMEDIRS = [
    "Genomes", "Results", "Dictionaries", "VCFs", "Annotations", "PAMs", "samplesIDs",
]

def is_folder_empty(folder: str) -> bool:
    return any(os.scandir(folder))


# Input chr1:11,130,540-11,130,751
def extractSequence(name, input_range, genome_selected):
    name = "_".join(name.split())
    current_working_directory = os.getcwd() + "/"
    chrom = input_range.split(":")[0]
    start_position = (
        input_range.split(":")[1]
        .split("-")[0]
        .replace(",", "")
        .replace(".", "")
        .replace(" ", "")
    )
    end_position = (
        input_range.split(":")[1]
        .split("-")[1]
        .replace(",", "")
        .replace(".", "")
        .replace(" ", "")
    )

    list_chr = [
        f
        for f in os.listdir(current_working_directory + "Genomes/" + genome_selected)
        if os.path.isfile(
            os.path.join(current_working_directory + "Genomes/" + genome_selected, f)
        )
        and not f.endswith(".fai")
    ]
    add_ext = ".fa"
    if ".fasta" in list_chr[0]:
        add_ext = ".fasta"
    with open(current_working_directory + name + ".bed", "w") as b:
        b.write(chrom + "\t" + start_position + "\t" + end_position)

    output_extract = subprocess.check_output(
        [
            "bedtools getfasta -fi "
            + current_working_directory
            + "Genomes/"
            + genome_selected
            + "/"
            + chrom
            + add_ext
            + " -bed "
            + current_working_directory
            + name
            + ".bed"
        ],
        shell=True,
    ).decode("utf-8")
    try:
        os.remove(
            current_working_directory
            + "Genomes/"
            + genome_selected
            + "/"
            + chrom
            + ".fa.fai"
        )
    except:
        pass
    try:
        os.remove(current_working_directory + name + ".bed")
    except:
        pass
    ret_string = output_extract.split("\n")[1].strip()
    return ret_string


def getGuides(extracted_seq, pam, len_guide, pam_begin):
    len_pam = len(pam)
    # dict
    len_guide = int(len_guide)
    pam_dict = {
        "A": "ARWMDHVQ",
        "C": "CYSMBHVQ",
        "G": "GRSKBDVQ",
        "T": "TYWKBDHQ",
        "R": "ARWMDHVSKBGQ",
        "Y": "CYSMBHVWKDTQ",
        "S": "CYSMBHVKDRGQ",
        "W": "ARWMDHVYKBTQ",
        "K": "GRSKBDVYWHTQ",
        "M": "ARWMDHVYSBCQ",
        "B": "CYSMBHVRKDGWTQ",
        "D": "ARWMDHVSKBGYTQ",
        "H": "ARWMDHVYSBCKTQ",
        "V": "ARWMDHVYSBCKGQ",
        "N": "ACGTRYSWKMBDHVQ",
    }
    list_prod = []
    for char in pam:
        list_prod.append(pam_dict[char])

    iupac_pam = []  # NNNNNNN NGG
    for element in itertools.product(*list_prod):
        iupac_pam.append("".join(element))

    rev_pam = str(Seq(pam).reverse_complement())
    list_prod = []
    for char in rev_pam:
        list_prod.append(pam_dict[char])

    # CCN NNNNNNN  -> results found with this pam must be reverse complemented
    iupac_pam_reverse = []
    for element in itertools.product(*list_prod):
        iupac_pam_reverse.append("".join(element))

    extracted_seq = extracted_seq.upper()
    len_sequence = len(extracted_seq)
    guides = []
    for pam in iupac_pam:
        pos = [m.start() for m in re.finditer("(?=" + pam + ")", extracted_seq)]
        if pos:
            for i in pos:
                if pam_begin:
                    if i > (len_sequence - len_guide - len_pam):
                        continue
                    guides.append(extracted_seq[i + len_pam : i + len_pam + len_guide])
                else:
                    if i < len_guide:
                        continue
                    # guides.append(extracted_seq[i-len_guide:i+len_pam])           # i is position where first char of pam is found, eg the N char in NNNNNN NGG
                    # print('1 for:' , extracted_seq[i-len_guide:i])
                    guides.append(extracted_seq[i - len_guide : i])
    for pam in iupac_pam_reverse:  # Negative strand
        pos = [m.start() for m in re.finditer("(?=" + pam + ")", extracted_seq)]
        if pos:
            for i in pos:
                if pam_begin:
                    if i < len_guide:
                        continue
                    guides.append(
                        str(Seq(extracted_seq[i - len_guide : i]).reverse_complement())
                    )
                else:
                    if i > (len_sequence - len_guide - len_pam):
                        continue
                    # guides.append(str(Seq(extracted_seq[i:i+len_pam+len_guide]).reverse_complement()))         # i is position where first char of pam is found, eg the first C char in CCN NNNNNN
                    # print('2 for:', str(Seq(extracted_seq[i + len_pam : i + len_guide + len_pam]).reverse_complement()))
                    guides.append(
                        str(
                            Seq(
                                extracted_seq[i + len_pam : i + len_guide + len_pam]
                            ).reverse_complement()
                        )
                    )
    return guides
    # return guides for when adding to app.py


def check_crisprme_dirtree() -> None:
    """Ensures that the working directory contains the required CRISPRme folder 
    structure.
    
    Checks for the existence of each expected directory and creates any that are 
    missing. One that cannot be created (a read-only working folder, no write permission)
    stops the run with one line that says to run from a folder you can write to, rather
    than a traceback. (crisprme.py with no arguments, which prints the help, makes no
    folder: C14.)
    """
    # check that working folder respect crisprme's directory tree structure
    for directory in CRISPRMEDIRS:
        if not os.path.exists(os.path.join(current_working_directory, directory)):
            # expected folder not found, create it (a run that started together
            # may have made it meanwhile)
            crisprmedir = os.path.join(current_working_directory, directory)
            try:
                os.makedirs(crisprmedir, exist_ok=True)
            except OSError as e:
                _unwritable(crisprmedir, e)

def _unwritable(path: str, exc: OSError) -> NoReturn:
    """Stops a run that cannot create ``path`` in the working directory, in one line."""
    error(f"cannot create {path}: {exc.strerror or exc}. Run CRISPRme from a working folder "
          f"you can write to.")


def _registry_data_type_for_search(args):
    """Best-effort read of the variant index ``data_type`` (Phase-2.1 registry manifest
    ``Dictionaries/registry_<...>/reg_<chrom>.idx``) for a complete-search, used to pick
    the context-aware default analysis mode. Returns one of ``sites-only`` /
    ``genotyped-unphased`` / ``genotyped-phased`` / ``hybrid``, or ``None`` when there is
    no variant panel or no readable manifest. NEVER raises (any failure -> None -> the
    population-level default)."""
    try:
        import json
        if "--vcf" not in args:
            return None  # reference-only search: no genotypes to resolve
        dic = os.path.join(current_working_directory, "Dictionaries")
        if not os.path.isdir(dic):
            return None
        # dataset hint(s) from --vcf (a VCF dir, or a list file naming vcf dir(s)) + genome
        vcf_val = args[args.index("--vcf") + 1]
        hints = []
        if os.path.isfile(vcf_val):
            try:
                with open(vcf_val) as fh:
                    hints = [os.path.basename(l.strip().rstrip("/")) for l in fh if l.strip()]
            except OSError:
                pass
        else:
            hints = [os.path.basename(vcf_val.rstrip("/"))]
        genome_hint = (os.path.basename(args[args.index("--genome") + 1].rstrip("/"))
                       if "--genome" in args else "")
        regdirs = [d for d in sorted(os.listdir(dic))
                   if d.startswith("registry_") and os.path.isdir(os.path.join(dic, d))]
        # match the SPECIFIC dataset first (the --vcf dir name); fall back to the genome
        # only when no dataset matches, and only then to a lone registry -- so that with
        # several indexes in one data dir (e.g. HGDP1kGP + mega, both registry_hg38_*) a
        # mega search is not misread as the phased panel.
        matched = [d for d in regdirs if any(h and h in d for h in hints)]
        if not matched and genome_hint:
            genome_matched = [d for d in regdirs if genome_hint in d]
            # Only adopt a genome-level match when it is UNAMBIGUOUS. If several panels
            # share the genome (e.g. registry_hg38_HGDP1kGP + registry_hg38_mega), the
            # searched panel has no registry of its own, and we must NOT borrow a sibling's
            # data_type -- leaving `matched` empty returns None -> the safe population-level
            # default, rather than silently defaulting to per-sample off a foreign panel.
            if len(genome_matched) == 1:
                matched = genome_matched
        if not matched and len(regdirs) == 1:
            matched = regdirs  # unambiguous single panel
        # A sites-only dataset does not decide for the datasets beside it: its own
        # post-analysis is population-level whatever the mode (new_simple_analysis.py),
        # and with it first by name, a phased dataset beside it lost its per-sample
        # default, which it has beside a sites-only dataset named later.
        sites_only = None
        for d in matched:
            dt = _registry_data_type(os.path.join(dic, d))
            if dt == "sites-only":
                sites_only = dt
            elif dt:
                return dt
        return sites_only
    except Exception:
        return None
    return None


def _registry_data_type(regdir):
    """The ``data_type`` of a registry folder's manifest (dataset-wide, so one manifest
    read suffices), or None when it holds no readable one. A registry built before the
    manifest had one (a mega index built locally) is sites-only by its aggregation, as
    tier0_registry._classify_data_type has it."""
    import json
    try:
        for f in sorted(os.listdir(regdir)):
            if f.startswith("reg_") and f.endswith(".idx"):
                with open(os.path.join(regdir, f)) as fh:
                    manifest = json.load(fh)
                dt = manifest.get("data_type") or (
                    "sites-only" if manifest.get("aggregation") == "info_af" else None)
                if dt:
                    return dt
    except (OSError, ValueError):
        pass
    return None


def _datasets_without_genotypes(vcf_list: str) -> List[str]:
    """The datasets of the --vcf list that a per-sample analysis cannot resolve here: a
    registry (Dictionaries/registry_<vcf>/) and neither a genotype store with something in
    it (genotypes_<vcf>/) nor the classic per-sample dictionaries (dictionaries_<vcf>/). A
    dataset with no registry is left out: its search builds the dictionaries from its VCFs,
    or stops for want of them. complete-search leaves out a sites-only one too, which has no
    genotypes to install: its post-analysis is the population-level one in any mode."""
    dicts = os.path.join(current_working_directory, "Dictionaries")
    found = []
    for vdir in resolve_vcf_dataset_dirs(vcf_list, current_working_directory):
        vcf = os.path.basename(os.path.normpath(vdir))
        if (os.path.isdir(os.path.join(dicts, f"registry_{vcf}"))
                and not _listdir(os.path.join(dicts, f"genotypes_{vcf}"))
                and not os.path.isdir(os.path.join(dicts, f"dictionaries_{vcf}"))
                and vcf not in found):
            found.append(vcf)
    return found


def _sites_only_vcfs(vdir: str) -> bool:
    """True when the VCF folder ``vdir`` holds .vcf.gz files and none of them has sample
    columns (a sites-only dataset, as the input validator tells one); False when one has
    them, or when there is none to read (a dataset installed as an index)."""
    vcfs = [os.path.join(vdir, f) for f in sorted(_listdir(vdir)) if f.endswith(".vcf.gz")]
    return bool(vcfs) and not any(_vcf_header_samples(vf) for vf in vcfs)


# The header line of a VCF whose one sample is the presence genotype
# PostProcess/synth_sites_gt.py writes on a sites-only VCF (its SITES_ONLY_MARK), so that the
# enricher windows its indels: no individual's genotypes.
SITES_ONLY_VCF_MARK = "##CRISPRme_sites_only="


def _sites_only_build(vdir: str):
    """How the VCFs of the folder ``vdir`` are sites-only, for build-index-only: "no
    samples" when none of them has sample columns, "presence" when every one either has
    none or is synth_sites_gt.py's presence genotype (its SITES_ONLY_VCF_MARK header
    line) and one is, else None (a genotyped dataset, or no VCF to read). A sites-only
    dataset has no genotypes to count, phase or list: its registry and indel frequencies
    come from its INFO AF fields (PostProcess/build_mega_registry.py and
    build_mega_indel_af.py), not from --samplesID."""
    import gzip as _gz

    vcfs = [os.path.join(vdir, f) for f in sorted(_listdir(vdir))
            if f.endswith((".vcf.gz", ".vcf"))]
    if not vcfs:
        return None
    kinds = set()
    for vf in vcfs:
        marked, samples = False, None
        try:
            with (_gz.open(vf, "rt") if vf.endswith(".gz") else open(vf)) as fh:
                for line in fh:
                    if line.startswith(SITES_ONLY_VCF_MARK):
                        marked = True
                    if line.startswith("#CHROM"):
                        samples = line.rstrip("\n").split("\t")[9:]
                        break
                    if not line.startswith("#"):
                        break
        except (OSError, EOFError, ValueError):
            return None
        if samples is None:
            return None
        if not samples:
            kinds.add("no samples")
        elif marked and len(samples) == 1:
            kinds.add("presence")
        else:
            return None
    return "presence" if "presence" in kinds else "no samples"


def print_help_complete_search() -> None:
    """Prints detailed help information for the complete-search functionality.

    Outputs a description of the pipeline and lists all available command-line 
    options to stderr, then exits the program.
    """
    # functionality description
    sys.stderr.write(
        "The complete-search functionality is an end-to-end automated pipeline "
        "that takes raw input files and performs the full workflow up to "
        "post-analysis. Starting from the user-provided genome, variants, guides, "
        "PAM and annotation files, it identifies potential CRISPR off-targets "
        "incorporating variant and haplotype information, and scores each "
        "candidate guide. The pipeline performs genome-wide searches, integrates "
        "annotation data, and generates comprehensive reports."
    )
    # options
    sys.stderr.write(
        "Options:\n"
        "\t--genome, specify the reference genome folder [REQUIRED]\n"
        "\t--vcf, specify a file listing VCF folders (one per line) [OPTIONAL]\n"
        "\t--guide, specify a file containing guide RNAs [REQUIRED if --sequence "
        "not provided]\n"
        "\t--sequence, specify a file with DNA sequences or BED coordinates to "
        "extract guides [REQUIRED if --guide not provided]\n"
        "\t--pam, specify a file containing the PAM sequence [REQUIRED]\n"
        "\t--be-window, specify the window to search for base editor "
        "susceptibility (e.g., --be-window 4,8) [OPTIONAL]\n"
        "\t--be-base, the base(s) for the chosen base editor (e.g., --be-base "
        "A,C) [OPTIONAL]\n"
        "\t--annotation, specify BED files with genome annotations (e.g., "
        "regulatory elements, enhancers). The fourth column must contain the "
        "annotation name. The input BED files may be plain or compressed with bgzip "
        "[OPTIONAL]\n"
        "\t(COSMIC cancer annotations are EXCLUDED by default because their "
        "commercial use requires a licence, Genome Research Ltd / Wellcome Sanger; "
        "terms: https://www.cosmickb.org/terms/. To include them, attest your licence "
        "ONCE with `crisprme.py cosmic-license enable` or in the web Settings -- the "
        "choice persists. Without it, COSMIC features are stripped from the output.)\n"
        "\t--personal_annotation, specify a BED file with personal genomic "
        "annotations. The fourth column must contain the annotation name. The "
        "file may be plain text or compressed with bgzip or gzip [OPTIONAL]\n"
        "\t--samplesID, specify a file listing sample files (one per line) "
        "present in samplesIDs folder [OPTIONAL: with --vcf, a dataset's "
        "samplesIDs/<dataset>.samplesID.txt is used without it, and with none the by-sample "
        "and population tables stay empty]\n"
        "\t--gene_annotation, specify gene annotation (e.g., GENCODE) to find "
        "nearest gene for each target (plain or bgzip-compressed BED) [OPTIONAL]\n"
        "\t--mm, number of mismatches allowed in the search [REQUIRED]\n"
        "\t--bDNA, number of DNA bulges allowed in the search [OPTIONAL; given neither "
        "--bDNA nor --bRNA, 1 DNA + 1 RNA bulge, the default budget (as the web form's), "
        "fewer where no index this search can use or build holds one, which it says; given "
        "one of them, the other is 0. A budget above 4 mismatches + 1 + 1 needs "
        "--max-total-edits raised to its sum]\n"
        "\t--bRNA, number of RNA bulges allowed in the search [OPTIONAL; as --bDNA]\n"
        "\t--merge, window size (nucleotides) to merge candidate off-targets "
        "using the highest scoring as pivot [default: 3]\n"
        "\t--sorting-criteria-scoring, comma-separated list to sort targets by "
        "scoring criteria: 'mm', 'bulges', or 'mm+bulges' [default: 'mm+bulges,mm']\n"
        "\t--sorting-criteria, comma-separated list to sort targets by 'mm', "
        "'bulges', or 'mm+bulges' [default: 'mm+bulges,mm']\n"
        "\t--output, specify the output folder name; results will be saved in "
        "Results/<name> [REQUIRED]\n"
        "\t--thread, set number of threads to use [default: 8]\n"
        "\t--index-path, use a prebuilt index library at this path "
        "(e.g. one made with 'build-index-only' or downloaded ahead of time) "
        "instead of building the index under the working directory; a missing "
        "matching reference index is a hard error. A variant index, with its "
        "INDELS index beside it, is read from this library first, then from the "
        "working directory's genome_library; its dictionaries and sample lists stay "
        "in the working directory [OPTIONAL]\n"
        "\t--prune-pam, serve the search from a PAM-less all-N index (e.g. an "
        "'NNNNNNNN' index), or a dedicated index of a PAM that holds the one given in "
        "--pam (NRR for NGG, NAG, NRG or NGA; NRG for NGG or NAG), by filtering it at "
        "search time to that PAM, so one flexible index answers any 3' PAM up to its "
        "flank width. A 5' PAM (Cas12a) needs an index built for a 5' PAM of its width, "
        "such as a dedicated one: the published PAM-less indexes store the flank on "
        "the 3' side. A search prunes by itself when no installed index serves it "
        "otherwise, and says so first: the flag is needed only to prune an all-N "
        "index as wide as the PAM, which serves unpruned too. From a flank as wide as the PAM the "
        "result is identical to a dedicated index built for that PAM; from a "
        "wider one of index format 1 (built by CRISPRitz 2.9.1 or earlier), a + "
        "strand PAM with 1 to (flank - PAM) nt after it to the end of a contig, "
        "and a - strand PAM in as many first nt of a contig, are not indexed (the "
        "search says so), and the index must have been built by CRISPRme 2.8.1 or "
        "later (METHODS.md section 9). It is searched more "
        "slowly than a dedicated index, so a dedicated index for the PAM, when "
        "installed, is still the one searched. Off by default [OPTIONAL]\n"
        "\t--max-total-edits, cap the TOTAL edits (mismatches + bulges) per "
        "reported alignment, pruned INSIDE the TST search so excess alignments "
        "are never generated (much faster + smaller intermediates). E.g. with "
        "--mm 6 --bDNA 2 --bRNA 2 --max-total-edits 6, a 4mm+1+1 alignment is "
        "kept but a 6mm+2+2 (=10) one is skipped. Default 6 (sized for the "
        "recommended 4mm + 1 DNA + 1 RNA bulge); set it >= "
        "mm+bDNA+bRNA to effectively disable. NOTE: the cap is on the alignment "
        "against the searched (possibly variant-enriched) genome; a variant that "
        "matches the guide lowers the searched edit count, so a VARIANT off-target's "
        "REF-based mismatches+bulges reported in the results can exceed the cap "
        "(reference off-targets are always <= the cap) [OPTIONAL]\n"
        "\t--max-degeneracy, the most ambiguous columns a reported SNP variant row may "
        "rest on, unless its carriers hold its variants together on one phased haplotype: "
        "columns of the variant genome where the reference base would be a mismatch, or "
        "break the PAM, and the row's allele fits. A worst-case alignment (population-level, "
        "or a dense window's) is cut back to the strongest within it; any other row resting "
        "on more without such carriers is left out. Rows resting on 2 or more such columns "
        "are rarely carried by anyone, but not never: in a population-level search, whose rows "
        "no phased carrier confirms, a K below 4 leaves out off-targets real people carry "
        "(per-sample rows of the IGH locus rest on up to 4 such columns), so use K >= 4 there. "
        "A population-level search with it skips, before expanding them, the raw targets "
        "every row of which would rest on more than K such columns (the K-skip: it reads "
        "the ALTs listed at each variant column and writes what the cap leaves, faster). "
        "Variant searches only; off by default "
        "[OPTIONAL]\n"
        "\t--no-haplotype-precheck, turn off the exact haplotype pre-check of a per-sample "
        "search: before a raw target of the variant genome is expanded into the haplotypes "
        "its carriers have, it is tested against the samples' genotypes, and skipped (its "
        "reference row is still written) when no sample, free to take at each variant column "
        "the reference base or any ALT it carries there, reaches the mismatch budget and the "
        "PAM; the same carriers-first test skips an overlaid indel target no carrier of its "
        "indel can have, in either analysis mode. It also turns off the K-skip of "
        "--max-degeneracy; the log says per chromosome which of them is off. The results "
        "are the same either way (none skips a target a row can come from); off, a dense "
        "region's raw targets are each expanded, as up to 2.8.1 "
        "(CRISPRME_HAPLOTYPE_PRECHECK=0 does the same) [OPTIONAL]\n"
        "\t--sites-only-density-guard, the bits of the sites-only density guard (default 20): "
        "of a sites-only dataset (e.g. the mega panel), whose rows no genotype checks, the "
        "candidates whose window spells 2^bits sequences or more are withheld from its SNP "
        "and indel post-analysis, and the regions they lie in are listed "
        "(*.sites_only_density_guard.bed; the report says how many). Such windows, the "
        "immunoglobulin loci above all, match nearly any guide, give combinations of 10 or "
        "more variants nobody is known to carry, and cost most of a search's time. A "
        "genotyped dataset's rows are untouched [OPTIONAL]\n"
        "\t--no-sites-only-density-guard, turn the sites-only density guard off: every "
        "candidate of a sites-only dataset is analysed [OPTIONAL]\n"
        "\t--full_input_validate, also run a full per-VCF-record scan (chromosome "
        "coverage, AF/FILTER consistency, POS bounds, multiallelic/breakend/"
        "duplicate/phasing survey) before launching the search; slower than the "
        "default lightweight checks, so opt-in [OPTIONAL]\n"
        "\t--per-sample, force per-sample genotype resolution into observed haplotypes for "
        "the SNP variant post-analysis: reports every per-sample haplotype with CONFIRMED "
        "cis phasing + named carrier samples + exact joint AF (the resolution the genotyped "
        "indexes are built for). Requires a genotyped index (no-op with a warning on "
        "sites-only panels); on one without the dict-less tiers (built without --samplesID) "
        "it names the carrier samples only. Its post-analysis skips the raw targets no "
        "sample's genotypes can produce (the haplotype pre-check: --no-haplotype-precheck) "
        "and, as the population-level one, runs in pieces over the --thread workers; up to "
        "2.8.1 it could be intractable on dense panels (measured 49h+ without completing on a "
        "4x-density panel) [OPTIONAL]\n"
        "\t--population-level, force the population-level analysis: one worst-possible "
        "PUTATIVE representative per variant window, exact worst-case CFD, dataset-level "
        "allele frequencies -- lossless for detection. A genotype-resolution choice, not a "
        "speed one: which mode is faster depends on the panel. On a dense panel of many "
        "samples, such as the default HGDP + 1000 Genomes index, the per-sample analysis is "
        "(its haplotype pre-check skips the dense windows' raw targets nobody carries), and "
        "beside mega too, whose densest windows the sites-only density guard withholds; on a "
        "small panel such as HPRC the population-level one can be (METHODS.md section 5). "
        "Use this to opt OUT of per-sample on a phased index [OPTIONAL]\n"
        "\t(DEFAULT, no flag: CRISPRme+ auto-selects the mode by index type -- PER-SAMPLE on "
        "a genotyped + PHASED index [e.g. the HGDP+1000G default: CONFIRMED cis + named "
        "carriers], POPULATION-LEVEL otherwise [sites-only / unphased / hybrid / "
        "reference-only]. --per-sample / --population-level override it.)\n"
        "\t--prioritize-observed, check the variant combinations of a sites-only dataset's "
        "rows (e.g. the mega panel's) against the phased HGDP + 1000 Genomes genotypes (the "
        "genotype oracle, which crisprme.py download installs: see its help), as the carrier "
        "gate below does for a genotyped dataset. Without the oracle installed the rows are "
        "reported unchecked, and the search says so [OPTIONAL]\n"
        "\t--no-prioritize-observed, turn the carrier gate off. By default a population-level "
        "search of a genotyped dataset checks each row's variant combination against the "
        "dataset's own phased genotypes (and indel genotypes): a combination of two or more "
        "variants that no haplotype carries and none of them reaches the row's CFD without "
        "(an allele at a PAM base the search's PAM leaves free, or a mismatch for a mismatch "
        "the CFD table scores alike, is not needed for the row's score), or variants (a "
        "single one too) every "
        "haplotype carrying which has an indel that changes the target, is ranked after every "
        "other row of the report, in a table of its own after the top-1000, out of the "
        "validation panel and the risk card; any other row keeps its place. The gate changes "
        "no row of the results: it writes *_carrier_gate.tsv beside them [OPTIONAL]\n"
        "\t--gate-min-expected, the number of panel haplotypes expected to carry a "
        "combination if its variants were independent, below which the carrier gate calls a "
        "combination none of them carries 'too rare to tell' (it is ranked after the others "
        "all the same). Default 3; 0 turns the distinction off [OPTIONAL]\n"
        "\t--alt-alignments / --no-alt-alignments, emit (or skip) the exhaustive "
        "alternative-alignments file (*_all_results_with_alternative_alignments.tsv = the "
        "non-best alignments per locus). Default follows the mode: OFF for a "
        "population-level analysis (the report is built from the best alignment per locus, "
        "so this only adds a large, slow-to-build companion file), ON for a per-sample one "
        "(the default on a phased genotyped index, or forced with --per-sample). "
        "Use --alt-alignments to force it, --no-alt-alignments to suppress it [OPTIONAL]\n"
        "\t--keep-intermediates, keep the bulky pre-integration working files (the merged "
        "non-best altMerge table, the raw all_results_with_alternative_alignments.tsv and "
        "observed_haplotypes_raw.tsv, and the per-chromosome population summaries -- tens "
        "of GB on a genome-wide run), and the sorted-annotation temp folders "
        "crisprme_annot_* / crisprme_pannot_* (in $CRISPRME_TMPDIR if set, else the "
        "working directory). By default the files are removed once the finalized "
        "integrated_results + report are produced, and the folders when the run ends, even "
        "if it fails; the canonical outputs (integrated_results.tsv/.zip, the report.zip, "
        "the alt-alignments .zip, the bestMerge table and the web .db index) are kept "
        "either way [OPTIONAL]\n"
        "\t--compute-backend, ML-scorer (CRISPR-Bulge) compute device: cpu (default) | "
        "cuda (NVIDIA/Linux GPU) | metal (Apple Silicon, self-tests and falls back to CPU) "
        "| auto (pick cuda->metal->cpu). CFD is always CPU. complete-search refuses to "
        "start while the cbulge scorer env or its weights are missing or broken: fix it "
        "with `crisprme.py scorer-env create` (diagnose with `crisprme.py scorer-env "
        "doctor`), or set CRISPRME_SKIP_SCORER_ENV=1 to run CFD-only (the CRISPR-Bulge "
        "scores read -1, and its risk score 0) [OPTIONAL]\n"
        "\t--report-full, build the FULL (non-slim) shareable report: in addition to the "
        "human-facing layer, bundle the heavy redundant data (complete "
        "integrated_results.tsv.gz, raw snp_snp_cooc.tsv.gz, the variant_created per-tier "
        "table, and high_variant_density_regions.bed.gz). Omit for the compact default "
        "report.zip [OPTIONAL]\n")
    sys.exit(1)


def error(msg: str) -> NoReturn:
    """Prints an error message to stderr and exits the program.

    This function is used to display error messages and terminate execution with 
    a non-zero status.
    
    Args:
        msg: The error message to display.
    """
    sys.stderr.write(f"Error: {msg}\n")
    sys.exit(1)


def loud_warn(lines) -> None:
    """Print a deliberately HARD-TO-MISS warning banner (bold red on a TTY, a plain
    boxed banner otherwise so it is still obvious in a piped build log). ``lines`` is a
    string or a list of strings (the banner body)."""
    if isinstance(lines, str):
        lines = [lines]
    use_color = hasattr(sys.stderr, "isatty") and sys.stderr.isatty()
    red, rst = ("\033[1;31m", "\033[0m") if use_color else ("", "")
    bar = "!" * 78
    body = "\n".join("!! " + ln for ln in lines)
    sys.stderr.write(f"\n{red}{bar}\n{body}\n{bar}{rst}\n\n")
    sys.stderr.flush()


def summarize_pipeline_failure(outputfolder: str) -> str:
    """Build a concise, actionable summary of a failed pipeline run.

    The search pipeline writes per-stage Start/End markers to ``log.txt`` and
    all subprocess stderr to ``log_error.txt``. On failure the user otherwise
    just sees "run failed"; this reads those two files to report WHICH stage
    failed (the last stage that started but never ended) and WHAT the actual
    error was (the tail of the error log), so a non-expert doesn't have to open
    and interpret the log files by hand.
    """
    lines = []
    log_txt = os.path.join(outputfolder, "log.txt")
    log_err = os.path.join(outputfolder, "log_error.txt")
    # the failing stage = the last one that started but has no matching End
    failing_stage = None
    try:
        started, ended = [], set()
        with open(log_txt, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[1] == "Start":
                    started.append(parts[0])
                elif len(parts) >= 2 and parts[1] == "End":
                    ended.add(parts[0])
        for stage in reversed(started):
            if stage not in ended:
                failing_stage = stage
                break
    except OSError:
        pass
    if failing_stage:
        lines.append(f"  Failed during stage: {failing_stage}")
    try:
        with open(log_err, encoding="utf-8", errors="replace") as fh:
            errlines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        if errlines:
            lines.append("  Last lines of the error log:")
            lines.extend(f"      {ln}" for ln in errlines[-15:])
    except OSError:
        pass
    lines.append(f"  Full error log: {log_err}")
    return "\n".join(lines)


# Every flag complete-search recognizes. Parsing here is argparse-free, so a flag
# nobody reads is silently ignored: `--prune-pams` would run a full genome-wide
# search with pruning quietly OFF, and the run would look successful until its
# results were compared against a dedicated index. Reject unknown flags up front
# instead. Keep in sync with print_help_complete_search(); the twin test
# PostProcess/test_complete_search_flags.py asserts every documented flag is here.
_COMPLETE_SEARCH_FLAGS = frozenset(
    {
        # documented in print_help_complete_search()
        "--alt-alignments", "--annotation", "--bDNA", "--bRNA", "--be-base",
        "--be-window", "--compute-backend", "--full_input_validate",
        "--gene_annotation", "--genome", "--guide", "--index-path",
        "--keep-intermediates", "--max-degeneracy", "--max-total-edits", "--merge",
        "--mm", "--no-alt-alignments", "--no-haplotype-precheck", "--output", "--pam",
        "--per-sample",
        "--personal_annotation", "--population-level", "--prune-pam",
        "--report-full", "--samplesID", "--sequence", "--sorting-criteria",
        "--sorting-criteria-scoring", "--thread", "--vcf",
        "--prioritize-observed", "--no-prioritize-observed", "--gate-min-expected",
        "--sites-only-density-guard", "--no-sites-only-density-guard",
        # accepted, deliberately not advertised in the help
        "--help",
        "--vcf-filter-pass-values",
        "--debug",  # read from sys.argv, so valid on any subcommand
        "--ci-cd-test",  # ditto
        # removed in 2.5.4: still recognized here so the explicit "was removed and
        # is IGNORED" warning below fires instead of a bare unknown-flag error
        "--fast", "--full",
    }
)


def _check_gate_min_expected(args: List[str]) -> float:
    """--gate-min-expected's value (default 3): a number >= 0."""
    if "--gate-min-expected" not in args:
        return 3.0
    try:
        value = float(args[args.index("--gate-min-expected") + 1])
    except (IndexError, ValueError):
        error("--gate-min-expected needs a number >= 0, e.g. --gate-min-expected 3")
    if not value >= 0 or value == float("inf"):
        error("--gate-min-expected needs a number >= 0, e.g. --gate-min-expected 3")
    return value


def _check_unknown_flags(args: List[str]) -> None:
    """Reject any complete-search flag we do not recognize, naming the nearest match."""
    unknown = [a for a in args if a.startswith("--") and a not in _COMPLETE_SEARCH_FLAGS]
    if not unknown:
        return
    described = []
    for flag in unknown:
        near = difflib.get_close_matches(
            flag, sorted(_COMPLETE_SEARCH_FLAGS), n=1, cutoff=0.6
        )
        described.append(f"{flag} (did you mean {near[0]}?)" if near else flag)
    error(
        f"unrecognized complete-search flag(s): {'; '.join(described)}. "
        "Run 'crisprme.py complete-search --help' for the supported flags."
    )


def _check_mandatory_args(args: List[str]) -> None:
    if "--genome" not in args:
        error("--genome is required")
    if "--guide" not in args and "--sequence" not in args:
        error("No input guide. One between --guide and --sequence must be specified")
    if "--pam" not in args:
        error("--pam is required")
    if "--mm" not in args:
        error("--mm is required")
    if "--output" not in args:
        error("--output is required")

def _check_genome(args: List[str], workdir: str = "", command: str = "complete-search") -> str:
    """Retrieves and validates the reference genome directory from command-line 
    arguments.

    Ensures the --genome argument is provided and points to an existing directory. 
    Raises an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        workdir: The working directory of ``command`` (where genome_library/ is), checked
            first: neither path may hold a space.
        command: The command that checks it, for its messages.

    Returns:
        The absolute path to the reference genome directory.

    Raises:
        SystemExit: If the --genome argument is missing or the specified directory 
            does not exist.
    """
    # The search script, which build-index-only runs too, takes the paths of the working
    # directory and of the genome folder into its shell commands unquoted, where a space
    # splits them: it then failed with a path that is no folder's (IDX-19). The working
    # directory first: a link made under it to the genome has its path.
    workdir = os.path.abspath(workdir or os.getcwd())
    if any(c.isspace() for c in workdir):
        error(f"The working directory {workdir!r} has a space in its path, which {command} "
              f"cannot take into its commands: run it from a folder whose whole path has no "
              f"space"
              + (" (or give a --path that has none)" if command == "build-index-only" else ""))
    try:  # read genome input genome folder path
        genomedir = os.path.abspath(args[args.index("--genome") + 1])
    except IndexError:  # no argument for --genome
        error("Missing input for --genome. Reference genome folder must be specified")
    if not os.path.isdir(genomedir):
        error("The folder specified for --genome does not exist")
    if any(c.isspace() for c in genomedir):
        error(f"The --genome folder {genomedir!r} has a space in its path, which {command} "
              f"cannot take into its commands: its whole path must have none. Move it, or link "
              f"it from the working directory under a name without one (ln -s '{genomedir}' "
              f"{os.path.join(workdir, 'Genomes', '<a name without spaces>')})")
    return genomedir

def _check_vcf(args: List[str], variant: bool) -> str:
    """Retrieves and validates the VCF configuration file from command-line 
    arguments.

    Ensures the --vcf argument is provided and points to an existing file if 
    variant-aware search is enabled. Raises an error if the argument is missing 
    or invalid.

    Args:
        args: List of command-line arguments.
        variant: Boolean indicating if variant-aware search is enabled.

    Returns:
        The absolute path to the VCF configuration file, or "_" if variant is False.

    Raises:
        SystemExit: If the --vcf argument is missing or the specified file does 
            not exist.
    """
    if not variant:
        return "_"
    try:
        vcfdir = os.path.realpath(args[args.index("--vcf") + 1])
    except IndexError:
        error("Missing input for --vcf. VCF config file must be specified")
    if not os.path.isfile(vcfdir):
        error("The config file specified for --vcf does not exist")
    return vcfdir

def _check_guide(args: List[str], guide: bool) -> str:
    """Retrieves and validates the guide file from command-line arguments.

    Ensures the --guide argument is provided and points to an existing file, and 
    checks for conflicting input flags. Raises an error if the argument is missing,
    invalid, or in conflict.

    Args:
        args: List of command-line arguments.

    Returns:
        The absolute path to the guide file.

    Raises:
        SystemExit: If the --guide argument is missing, the specified file does 
            not exist, or there is a conflict with --sequence.
    """
    if not guide:
        return ""
    if "--guide" in args and "--sequence" in args:
        error("Error: Conflicting flags --guide and --sequence. Use only one")
    try:
        guidefile = os.path.abspath(args[args.index("--guide") + 1])
    except IndexError:
        error("Missing input for --guide. Guide file file must be specified")
    if not os.path.isfile(guidefile):
        error("The file specified for --guide does not exist")
    return guidefile

def _check_sequence(args: List[str], sequence: bool) -> str:
    """Retrieves and validates the sequence file from command-line arguments.

    Ensures the --sequence argument is provided and points to an existing file, 
    and checks for conflicting input flags. Raises an error if the argument is 
    missing, invalid, or in conflict.

    Args:
        args: List of command-line arguments.

    Returns:
        The absolute path to the sequence file.

    Raises:
        SystemExit: If the --sequence argument is missing, the specified file does 
            not exist, or there is a conflict with --guide.
    """
    if not sequence:
        return ""
    if "--guide" in args and "--sequence" in args:
        error("Error: Conflicting flags --guide and --sequence. Use only one")
    try:
        sequence_file = os.path.abspath(args[args.index("--sequence") + 1])
    except IndexError:
        error("Missing input for --sequence. Guide file file must be specified")
    if not os.path.isfile(sequence_file):
        error("The file specified for --sequence does not exist")
    return sequence_file

def _check_pam(args: List[str]) -> str:
    """Retrieves and validates the PAM file from command-line arguments.

    Ensures the --pam argument is provided and points to an existing file. Raises 
    an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.

    Returns:
        The absolute path to the PAM file.

    Raises:
        SystemExit: If the --pam argument is missing or the specified file does 
            not exist.
    """
    try:
        pamfile = os.path.abspath(args[args.index("--pam") + 1])
    except IndexError:
        error("Missing input for --pam. PAM file file must be specified")
        exit(1)
    if not os.path.isfile(pamfile):
        error("The file specified for --pam does not exist")
    return pamfile

def _check_pam_file(pamfile: str) -> None:
    """Refuses, in one line, a PAM file complete-search cannot read: one named against the
    <length>-<motif>-<CasName>.txt convention (the nuclease's name is read from its name),
    one holding more than one motif line (a single IUPAC motif per file is supported), and
    one whose first line is not '<motif> <PAM length>'. complete-search checks it before
    anything is done: these ended the search in a traceback, once the annotation was sorted
    and the output folder made.

    Args:
        pamfile: Path to the PAM file, which exists (_check_pam).

    Raises:
        SystemExit: If the PAM file is one of these, or cannot be read.
    """
    name = os.path.basename(pamfile)
    if len(name.split(".")[0].split("-")) < 3:
        error(
            f"Invalid PAM filename '{name}': expected the '<length>-<motif>-<CasName>.txt' "
            "convention (e.g. 20bp-NGG-SpCas9.txt)."
        )
    try:
        with open(pamfile) as fh:
            line = fh.readline()
            more = any(rest.strip() for rest in fh)
    except (OSError, UnicodeDecodeError) as e:
        error(f"cannot read the PAM file '{pamfile}': {e}")
    # the motif and the PAM's length, one space apart, as the search reads them (the last
    # field for the length, the first for the motif): a line of the length alone, or with a
    # third field, passed a check of its last field, and a blank first line, with the motif
    # on the next, was refused as a file of two motif lines (the focused review of f8dbe73)
    fields = line.split(" ")
    try:
        int(fields[-1])
        well_formed = len(fields) == 2 and bool(fields[0])
    except ValueError:
        well_formed = False
    if not well_formed:
        error(
            f"The PAM file '{pamfile}' must hold the motif and the PAM's length on its first "
            "line, as in 'NNNNNNNNNNNNNNNNNNNNNGG 3' (a negative length for a PAM at the 5' "
            "end of the guide)."
        )
    if more:
        error(
            f"Only one PAM motif per file is supported; the PAM file '{pamfile}' contains "
            "more than one non-empty line. Combine the motifs into a single IUPAC motif "
            "(e.g. NAG + NGG -> NRG)."
        )

def _check_index_path(args: List[str]) -> str:
    """Retrieves and validates the prebuilt reference-index library (--index-path) from
    command-line arguments: an index made with build-index-only, or one downloaded ahead of
    time, looked up there rather than built under the working directory (a missing index
    is then a hard error downstream).

    Args:
        args: List of command-line arguments.

    Returns:
        The absolute path to the index library, or "_" without --index-path.

    Raises:
        SystemExit: If --index-path has no value, or names no folder.
    """
    if "--index-path" not in args:
        return "_"
    try:
        index_path = args[args.index("--index-path") + 1]
    except IndexError:
        error("Missing input for --index-path")
    if index_path.startswith("--"):
        error("Please input a value for flag --index-path")
    index_path = os.path.abspath(index_path)
    if not os.path.isdir(index_path):
        error(f"The index path {index_path} does not exist or is not a directory")
    return index_path

def _check_vcf_filter_pass_values(args: List[str]) -> str:
    """Retrieves the VCF FILTER values a variant search treats as passing
    (--vcf-filter-pass-values) from command-line arguments.

    Args:
        args: List of command-line arguments.

    Returns:
        The comma-separated values, "PASS,." (VCF spec 1.6.1) without the flag.

    Raises:
        SystemExit: If --vcf-filter-pass-values has no value.
    """
    if "--vcf-filter-pass-values" not in args:
        return "PASS,."
    try:
        values = args[args.index("--vcf-filter-pass-values") + 1]
    except IndexError:
        error("Missing input for --vcf-filter-pass-values")
    if values.startswith("--"):
        error("Please input a value for flag --vcf-filter-pass-values")
    return values

def _check_be_window(args: List[str], be_window: bool) -> Tuple[int, int]:
    """Retrieves and validates the base editing window from command-line arguments.

    Ensures the --be-window argument is provided and correctly formatted, and 
    checks for required dependencies. Raises an error if the argument is missing, 
    invalid, or in conflict.

    Args:
        args: List of command-line arguments.

    Returns:
        A tuple containing the start and end positions of the base editing window.

    Raises:
        SystemExit: If the --be-window argument is missing, incorrectly formatted, 
            or if --be-base is not provided when required.
    """
    if not be_window:
        return 1, 0
    if "--be-window" in args and "--be-base" not in args:
        error(
            "Missing --be-base argument. Please input the base editor to check "
            "in the specified window"
        )
    try:
        base_window = args[args.index("--be-window") + 1]
    except IndexError:
        error("Missing input for --be-window. Base editing window file must be specified")
    try:
        base_start, base_end = base_window.strip().split(",")
        base_start, base_end = int(base_start), int(base_end)
    except Exception:
        error("Invalid base editing window specified")
    if base_end < base_start:
        error("Invalid base editing window specified")
    return base_start, base_end

def _check_be_base(args: List[str], be_base: bool) -> str:
    """Retrieves and validates the base editor set from command-line arguments.

    Ensures the --be-base argument is provided and contains only valid nucleotide 
    characters, and checks for required dependencies. Raises an error if the argument 
    is missing, invalid, or in conflict.

    Args:
        args: List of command-line arguments.

    Returns:
        The base editor set as a string.

    Raises:
        SystemExit: If the --be-base argument is missing, contains invalid characters, 
            or --be-window is not provided when required.
    """
    if not be_base:
        return "none"
    if "--be-base" in args and "--be-window" not in args:
        error(
            "Missing --be-window argument. Please input the base editing window "
            "to check for the specified editor"
        )
    try:
        base_set = args[args.index("--be-base") + 1]
    except IndexError:
        error("Missing input for --be-base. Base editor file must be specified")
    if any(nt not in VALID_CHARS for nt in base_set.strip().split(",")):
        error("Invalid editor specified")
    return base_set 

def _decompress_file(fname: str, outfname: str) -> str:
    """Decompresses a bgzipped file to a specified output file.

    Uses gunzip to decompress the input file and writes the result to the output 
    file. Raises an error if decompression fails.

    Args:
        fname: Path to the gzipped input file.
        outfname: Path where the decompressed file will be written.

    Returns:
        The path to the decompressed output file.

    Raises:
        SystemExit: If decompression fails.
    """
    code = subprocess.call(f"gunzip -k -c {fname} > {outfname}", shell=True)
    if code != 0:
        error("Decompressing file failed")
    assert os.path.isfile(outfname)
    return outfname

def _compress_file(fname: str) -> str:
    """Compresses a file using bgzip and returns the path to the compressed file.

    Uses bgzip to compress the specified file. Raises an error if compression fails.

    Args:
        fname: Path to the file to be compressed.

    Returns:
        The path to the compressed file with a .gz extension.

    Raises:
        SystemExit: If compression fails.
    """
    code = subprocess.call(f"bgzip -f {fname}", shell=True)
    if code != 0:
        error("Compressing and indexing file failed")
    assert os.path.isfile(f"{fname}.gz")
    return f"{fname}.gz"

def _sort_bed(fname: str, outfname: str) -> str:
    """Sorts a BED file and writes the sorted output to a new file.

    Uses sort-bed to sort the input BED file and saves the result to the specified 
    output file. Raises an error if sorting fails.

    Args:
        fname: Path to the input BED file.
        outfname: Path where the sorted BED file will be written.

    Returns:
        The path to the sorted BED file.

    Raises:
        SystemExit: If sorting fails.
    """
    code = subprocess.call(f"sort-bed {fname} > {outfname}", shell=True)
    if code != 0:
        error("Sorting BED file failed")
    assert os.path.isfile(outfname)
    return outfname

def _cat_files(fname1: str, fname2: str, outfname: str) -> str:
    """Concatenates two files and writes the result to a new file.

    Uses the cat command to combine the contents of two files into a single output 
    file. Raises an error if concatenation fails.

    Args:
        fname1: Path to the first input file.
        fname2: Path to the second input file.
        outfname: Path where the concatenated file will be written.

    Returns:
        The path to the concatenated output file.

    Raises:
        SystemExit: If concatenation fails.
    """
    code = subprocess.call(f"cat {fname1} {fname2} > {outfname}", shell=True)
    if code != 0:
        error("Concatenating files failed")
    assert os.path.isfile(outfname)
    return outfname

def _mv_file(fname: str, outfname: str) -> str:
    """Renames or moves a file to a new location.

    Uses the mv command to move or rename the specified file. Raises an error if 
    the operation fails.

    Args:
        fname: Path to the source file.
        outfname: Path to the destination file.

    Returns:
        The path to the moved or renamed file.

    Raises:
        SystemExit: If the move or rename operation fails.
    """
    code = subprocess.call(f"mv {fname} {outfname}", shell=True)
    if code != 0:
        error("Renaming file failed")
    assert os.path.isfile(outfname)
    return outfname

def _rm_files(fnames: List[str]) -> None:
    """Removes a list of files from the filesystem.

    Iterates over the provided list of file paths and deletes each file. Raises 
    an error if any file cannot be removed.

    Args:
        fnames: List of file paths to remove.

    Raises:
        SystemExit: If removing any file fails.
    """
    for fname in fnames:
        if os.path.isfile(fname):
            code = subprocess.call(f"rm {fname}", shell=True)
            if code != 0:
                error("Failed removing file")


def _refuse_no_temp_folder(candidates: "Optional[List[str]]" = None) -> None:
    """Stops complete-search before anything is made when no temporary folder can be
    written: the CRISPR-Bulge scorer and the report make theirs in $TMPDIR (which
    $CRISPRME_TMPDIR sets: _configure_tmpdir), else /tmp, /var/tmp or /usr/tmp, from stages
    whose own folder may be read-only. A search with none (docker run --read-only without
    --tmpfs /tmp) ended with exit 0, CRISPR-Bulge scores of -1, no report zip, and a WARNING
    in its error log alone (final confirmation of 2.8.1). ``candidates``: the folders to
    try, those by default: tempfile's list ($TMPDIR, $TEMP and $TMP when set, then /tmp,
    /var/tmp and /usr/tmp) but its last resort, the current folder, which is not the
    folder of those stages. A folder set by hand is kept, the current one included: a
    read-only container whose temporary folder is the data volume it works in (-w /DATA
    -e CRISPRME_TMPDIR=/DATA) runs, as in 2.8.1."""
    import tempfile

    if candidates is None:
        # (tempfile's last entry is always that last resort)
        candidates = list(dict.fromkeys(tempfile._candidate_tempdir_list()[:-1]))
    for folder in candidates:
        try:
            with tempfile.NamedTemporaryFile(dir=folder, prefix=".crisprme_tmpcheck_"):
                return
        except OSError:
            continue
    error(
        f"No temporary folder can be written here ({', '.join(candidates)}): the "
        f"CRISPR-Bulge scorer and the report write their temporary files there, and "
        f"without one a search reports no CRISPR-Bulge score and writes no report. Set "
        f"CRISPRME_TMPDIR to a writable folder (e.g. one on the data volume, -e "
        f"CRISPRME_TMPDIR=/DATA/crisprme_tmp), or give the container a /tmp (docker run "
        f"--tmpfs /tmp)"
    )


def _writable_tmp_base() -> "Optional[str]":
    """Pick a roomy, writable base dir for annotation intermediates so a small or
    full ``/tmp`` (common in HPC/containers) does not break annotation prep (#138).

    Prefers an explicit ``$CRISPRME_TMPDIR``, then the current working directory
    (the job/output dir, which lives on the roomy data disk where the search
    already writes its results), and finally ``None`` -- letting ``tempfile`` use
    its default (``$TMPDIR`` or ``/tmp``). Never returns a read-only dir, so the
    #97 read-only-install guarantee is preserved.
    """
    for cand in (os.environ.get("CRISPRME_TMPDIR"), os.getcwd()):
        if cand and os.path.isdir(cand) and os.access(cand, os.W_OK):
            return cand
    return None


def _sort_annotation(annotationfile: str) -> str:
    """Sorts, compresses, and replaces a BED annotation file for downstream
    analysis.

    Sorts the input annotation file, compresses it with bgzip, 
    and replaces the original file. Raises an error if any step fails.

    Args:
        annotationfile: Path to the input annotation file.

    Returns:
        The path to the sorted and compressed annotation file.

    Raises:
        SystemExit: If decompression, sorting, compression, or renaming fails.
    """
    # sort-bed needs an uncompressed BED. Accept either a plain .bed or a
    # bgzipped .bed.gz (setup/complete-test download the latter). Read-only-safe:
    # decompress/sort/compress through a per-invocation temp dir and return the
    # temp .gz, so the (possibly shared or read-only) install annotation dir is
    # never written to and concurrent jobs cannot race on it (#97).
    import tempfile

    tmpdir = tempfile.mkdtemp(prefix="crisprme_annot_", dir=_writable_tmp_base())
    _ANNOTATION_TMPDIRS.append(tmpdir)
    if annotationfile.endswith(".gz"):
        plain_path = os.path.join(tmpdir, "annotation.bed")
        _decompress_file(annotationfile, plain_path)  # gz -> temp plain
    elif os.path.isfile(annotationfile):
        plain_path = annotationfile  # plain input; sort-bed only reads it
    elif os.path.isfile(f"{annotationfile}.gz"):
        plain_path = os.path.join(tmpdir, "annotation.bed")
        _decompress_file(f"{annotationfile}.gz", plain_path)
    else:
        error(f"Annotation file not found: {annotationfile}")
    annotationfile_sorted = _sort_bed(
        plain_path, os.path.join(tmpdir, "annotation.sorted.bed")
    )
    return _compress_file(annotationfile_sorted)  # temp annotation.sorted.bed.gz


# The per-run annotation temp folders this process made (crisprme_annot_* by
# _sort_annotation, crisprme_pannot_* by _process_personal_annotation), in the
# working directory unless $CRISPRME_TMPDIR is set. The pipeline reads them, and
# gunzips back into them, until it ends, so they are removed only once the subcommand
# that made them is over: see _run_and_remove_annotation_tmpdirs. Never another job's,
# and never one complete_search has handed to a pipeline that may still be running.
_ANNOTATION_TMPDIRS = []


def _run_and_remove_annotation_tmpdirs(subcommand) -> None:
    """Runs a subcommand that sorts annotations (complete-search, assembly-search),
    then removes the annotation temp folders it made, whether it returned or failed
    (an error() exit, the exit of a failed pipeline). Left behind, they took ~1.7 GB
    per annotated search with the shipped annotations. --keep-intermediates
    (CRISPRME_KEEP_INTERMEDIATES=True) keeps them, like the pipeline's other working
    files. So does a Ctrl-C or a signal that leaves the pipeline, or its workers,
    running on them: complete_search lists them again only once it has ended.
    """
    try:
        subcommand()
    finally:
        keep = ("--keep-intermediates" in input_args
                or os.environ.get("CRISPRME_KEEP_INTERMEDIATES") == "True")
        if not keep:
            for tmpdir in _ANNOTATION_TMPDIRS:
                shutil.rmtree(tmpdir, ignore_errors=True)


def _apply_cosmic_license(args: List[str], annotationfile: str) -> str:
    """Gate COSMIC on the user's licence attestation (licence-safe default).

    COSMIC commercial use requires a licence (Genome Research Ltd / Wellcome
    Sanger). CRISPRme+'s built-in bundle bakes COSMIC in, so unless the user has
    persistently attested a licence -- via ``crisprme.py cosmic-license enable`` or
    the web Settings (both stored in ``Annotations/.cosmic_license.json``) -- COSMIC
    rows are stripped from the annotation to a cached sibling and that COSMIC-free
    file is used instead. Returns the path to use (original when licensed or already
    COSMIC-free).
    """
    try:
        import cosmic_license as _c  # PostProcess is on sys.path (script_path)
    except Exception:
        return annotationfile  # helper unavailable -> leave annotation untouched
    ann_dir = os.path.join(current_working_directory, "Annotations")
    licensed = _c.cosmic_enabled(ann_dir)
    if licensed or not _c.bed_has_cosmic(annotationfile):
        return annotationfile
    base = os.path.basename(annotationfile)
    stripped = os.path.join(os.path.dirname(annotationfile), f".nocosmic.{base}")
    try:
        src_sig = str(int(os.path.getmtime(annotationfile)))
    except OSError:
        src_sig = "0"
    sigp = stripped + ".sig"
    fresh = (
        os.path.isfile(stripped)
        and os.path.isfile(sigp)
        and open(sigp).read() == src_sig
    )
    if not fresh:
        try:
            _kept, dropped = _c.strip_cosmic(annotationfile, stripped)
            with open(sigp, "w") as fh:
                fh.write(src_sig)
        except OSError:
            # annotation dir not writable (read-only / shared install): fall back to a
            # roomy writable base -- $CRISPRME_TMPDIR, else the cwd data disk, else the
            # tempfile default -- rather than assuming /tmp has room. In a folder of this
            # run's own there (mkdtemp: 0700, a new name), removed with the annotation
            # temp folders: a fixed name in a shared /tmp is one any other user of the
            # machine can make first, the run then writing through it and reading it back.
            import tempfile
            tmpdir = tempfile.mkdtemp(prefix="crisprme_nocosmic_", dir=_writable_tmp_base())
            _ANNOTATION_TMPDIRS.append(tmpdir)
            stripped = os.path.join(tmpdir, f".nocosmic.{base}")
            _kept, dropped = _c.strip_cosmic(annotationfile, stripped)
        print(
            "[complete-search] COSMIC EXCLUDED from annotation (licence-safe default): "
            f"dropped {dropped} COSMIC feature(s). COSMIC commercial use requires a "
            "licence (Genome Research Ltd / Wellcome Sanger; https://www.cosmickb.org/terms/). "
            "To include it, run `crisprme.py cosmic-license enable` once, or attest in the "
            "web Settings."
        )
    return stripped


def print_help_cosmic_license() -> None:
    """``cosmic-license --help``. The top-level help tells the reader to type
    ``<function> --help``; this one answered "Error: Usage: ..." and exited 1."""
    sys.stderr.write(
        "Persist the COSMIC annotation licence attestation, so the choice need not be\n"
        "repeated per search. COSMIC is EXCLUDED by default.\n\n"
        "Usage: crisprme.py cosmic-license {enable|disable|status} [--accept]\n\n"
        "  status            report the current setting (the default with no action)\n"
        "  enable            attest a COSMIC licence and include COSMIC annotations\n"
        "  disable           exclude COSMIC annotations again\n"
        "  --accept, -y      confirm non-interactively (Docker, CI); 'enable' otherwise\n"
        "                    asks for confirmation on the terminal\n\n"
        "The choice is stored in <data>/Annotations/.cosmic_license.json, shared with\n"
        "the web Settings toggle. COSMIC commercial use requires a licence (Genome\n"
        "Research Ltd / Wellcome Sanger): https://www.cosmickb.org/terms/\n"
    )
    sys.exit(1)


def print_help_scorer_env() -> None:
    """``scorer-env --help``. As above: it had no help, only a usage error."""
    sys.stderr.write(
        "Manage the isolated conda environment of the CRISPR-Bulge ML off-target\n"
        "scorer (TensorFlow), kept apart so its heavy pins never touch the main\n"
        "environment.\n\n"
        "Usage: crisprme.py scorer-env {create|check|update|list|doctor} [--gpu] [--force]\n\n"
        "  create            build the 'cbulge' env and fetch the model weights\n"
        "  check             report the env, its packages, and run a compute self-test\n"
        "  update            rebuild it against the current pins\n"
        "  list              list the scorer envs that exist\n"
        "  doctor            diagnose a broken env and say what to do\n"
        "  --gpu             prefer the CUDA build of TensorFlow where one exists\n"
        "  --force           rebuild even if the env is already present\n\n"
        "A search stops before it starts if this env is missing or broken, naming the\n"
        "fix; set CRISPRME_SKIP_SCORER_ENV=1 to run CFD-only instead.\n"
    )
    sys.exit(1)


def cosmic_license_cmd() -> None:
    """``crisprme.py cosmic-license {enable|disable|status}`` -- persist the COSMIC
    annotation licence attestation.

    The choice is stored once in ``<data>/Annotations/.cosmic_license.json`` (shared
    with the web Settings toggle), so it need not be repeated per search. COSMIC is
    EXCLUDED by default; ``enable`` requires an explicit confirmation (interactive, or
    ``--accept`` / ``-y`` for non-interactive/Docker use). COSMIC commercial use
    requires a licence (Genome Research Ltd / Wellcome Sanger); terms:
    https://www.cosmickb.org/terms/ .
    """
    import cosmic_license as _c

    ann_dir = os.path.join(current_working_directory, "Annotations")
    args = sys.argv
    if "--help" in args or "-h" in args:
        _show_help(print_help_cosmic_license, True)
    action = args[2].lower() if len(args) > 2 else "status"
    if action not in ("enable", "disable", "status"):
        error("Usage: crisprme.py cosmic-license {enable|disable|status} [--accept]")
    if action == "status":
        rec = _c.get_cosmic_license(ann_dir)
        on = bool(rec.get("enabled"))
        print(
            "COSMIC annotations: "
            + ("ENABLED (licence attested)" if on else "DISABLED (default; excluded from output)")
        )
        if rec.get("attestation"):
            print(f"  attestation: {rec['attestation']}")
        print(f"  flag file: {_c.license_path(ann_dir)}")
        return
    if action == "disable":
        _c.set_cosmic_license(ann_dir, False)
        print(
            "COSMIC DISABLED. COSMIC (cancer) annotations are now EXCLUDED from every "
            "search (licence-safe default)."
        )
        return
    # enable -> require an explicit confirmation
    print(
        "COSMIC (Catalogue Of Somatic Mutations In Cancer) is developed and owned by\n"
        "Genome Research Ltd (Wellcome Sanger Institute). It is FREE for academic /\n"
        "non-commercial research (with registration), but COMMERCIAL use requires a\n"
        "separate licence from QIAGEN. Full terms: https://www.cosmickb.org/terms/\n"
    )
    accepted = any(f in args for f in ("--accept", "-y", "--yes"))
    if not accepted:
        try:
            resp = input(
                "Do you confirm you hold a COSMIC licence appropriate for your use? "
                "Type 'yes' to confirm: "
            ).strip().lower()
        except EOFError:
            resp = ""
        if resp not in ("yes", "y"):
            print("Not confirmed -- COSMIC remains DISABLED (excluded from output).")
            return
    _c.set_cosmic_license(ann_dir, True, "attested via CLI (cosmic-license enable)")
    print(
        "COSMIC ENABLED. COSMIC (cancer) annotations will be INCLUDED in searches. You "
        "are responsible for holding a valid COSMIC licence appropriate for your use."
    )


def scorer_env_cmd() -> None:
    """``crisprme.py scorer-env {create|check|update|list|doctor} [--gpu] [--force]``

    Manage the dedicated conda env(s) for the ML off-target scorers (CRISPR-Bulge),
    which run in their own TensorFlow env so their pinned deps never touch the main
    CRISPRme stack. ``check``/``doctor`` probe health (imports + weights) and persist
    the result to ``<data>/Annotations/.scorer_env.json``; ``create``/``update`` build
    or repair the env (CPU by default; ``--gpu`` for the CUDA build).
    """
    import scorer_env as _se

    args = sys.argv
    if "--help" in sys.argv or "-h" in sys.argv:
        _show_help(print_help_scorer_env, True)
    action = args[2].lower() if len(args) > 2 else "check"
    if action not in ("create", "check", "update", "list", "doctor", "status"):
        error("Usage: crisprme.py scorer-env {create|check|update|list|doctor} [--gpu] [--force]")
    gpu = "--gpu" in args
    force = "--force" in args
    # optional explicit env name as the 3rd positional (else the default 'cbulge')
    name = _se.DEFAULT_ENV
    if len(args) > 3 and not args[3].startswith("-"):
        name = args[3]
    ann_dir = os.path.join(current_working_directory, "Annotations")

    if action == "list":
        mgr = _se.detect_env_manager()
        print("Scorer environments:")
        for env_name, spec in _se.SCORER_ENVS.items():
            present = "present" if _se.env_exists(env_name) else "absent"
            print(f"  {env_name}: {present} — {spec['description']}")
        print(f"  env manager: {mgr[1] + ' (' + mgr[0] + ')' if mgr else 'NONE FOUND'}")
        return

    if name not in _se.SCORER_ENVS:
        error(f"unknown scorer env '{name}' (known: {', '.join(sorted(_se.SCORER_ENVS))})")

    if action in ("create", "update"):
        if action == "create":
            ok, msg = _se.create_env(name, gpu=gpu, force=force)
        else:
            ok, msg = _se.update_env(name, gpu=gpu)
        print(f"[scorer-env] {name}: {msg}")
        rec = _se.health_check(name)
        print(_se.render_health(rec))
        _se.set_scorer_env_state(ann_dir, rec)
        sys.exit(0 if ok else 1)

    # check / doctor / status -> probe + persist
    rec = _se.health_check(name)
    print(_se.render_health(rec))
    # COMPUTE self-test (not just an import probe): confirms the scorer returns real,
    # distinct scores -- catches a miscomputing backend / missing weights that the
    # import-only health_check cannot. Escalates status to ERROR on failure.
    if rec.get("status") != _se.ERROR:
        st_ok, st_msg = _se.selftest(name)
        print(f"  compute self-test: {'OK' if st_ok else 'FAIL'} — {st_msg}")
        if not st_ok:
            rec["status"] = _se.ERROR
            rec.setdefault("issues", []).append((_se.ERROR, "compute self-test failed: " + st_msg))
    _se.set_scorer_env_state(ann_dir, rec)
    if action == "doctor" and rec["status"] != _se.OK:
        print("\nSuggested fix:")
        if any(level == _se.ERROR for level, _ in rec["issues"]):
            print(f"  crisprme.py scorer-env create{' --gpu' if gpu else ''}")
        else:
            print("  set CBULGE_REPO to the CRISPR-Bulge source "
                  "(P4 will fetch weights from HuggingFace automatically).")
    sys.exit(0 if rec["status"] != _se.ERROR else 1)


def _merge_default_intogen(annotationfile: str) -> str:
    """Merge the default IntOGen (CC0) cancer-driver track into the annotation.

    IntOGen is the licence-free cancer-gene flag and is ON by default. The web merges
    it via the annotation manager; the CLI takes a single ``--annotation`` file, so
    here we append the shipped IntOGen track (if installed and not already present) so
    CLI searches flag driver genes (``Annotation_INTOGEN``) exactly like the web. No-op
    when the track is absent (e.g. non-hg38) or already merged. Returns the path to use.
    """
    intogen = os.path.join(
        current_working_directory, "Annotations", "intogen_drivers.hg38.bed.gz"
    )
    if not os.path.isfile(intogen):
        return annotationfile
    import gzip as _gz

    def _op(p):
        return _gz.open(p, "rt") if p.endswith(".gz") else open(p, "rt")

    try:  # already carries IntOGen rows? -> nothing to do
        with _op(annotationfile) as fh:
            for line in fh:
                if "_INTOGEN" in line:
                    return annotationfile
    except OSError:
        return annotationfile
    base = os.path.basename(annotationfile)
    if base.endswith(".gz"):
        base = base[:-3]
    merged = os.path.join(os.path.dirname(annotationfile) or ".", f".withintogen.{base}")
    try:
        sig = f"{int(os.path.getmtime(annotationfile))}:{int(os.path.getmtime(intogen))}"
    except OSError:
        sig = "0:0"
    sigp = merged + ".sig"
    fresh = (
        os.path.isfile(merged)
        and os.path.isfile(sigp)
        and open(sigp).read() == sig
    )
    if not fresh:
        try:
            with open(merged, "w") as out:
                for src in (annotationfile, intogen):
                    with _op(src) as fh:
                        for line in fh:
                            out.write(line if line.endswith("\n") else line + "\n")
            with open(sigp, "w") as fh:
                fh.write(sig)
        except OSError:
            return annotationfile  # not writable -> proceed without IntOGen rather than crash
        print(
            "[complete-search] IntOGen (CC0) cancer-driver annotations merged by default "
            "(Annotation_INTOGEN)."
        )
    return merged


def _check_annotation(args: List[str], annotation: bool) -> str:
    """Retrieves and validates the annotation file from command-line arguments.

    Ensures the --annotation argument is provided and points to an existing file, 
    or returns a mock file if not specified. Raises an error if the argument is 
    missing or invalid.

    Args:
        args: List of command-line arguments.
        annotation: Boolean indicating if annotation is required.

    Returns:
        The absolute path to the annotation file, or a mock file if annotation is 
            not required.

    Raises:
        SystemExit: If the --annotation argument is required but missing, or the 
            specified file does not exist.
    """
    if not annotation:
        return os.path.join(script_path, "vuoto.txt")  # mock annotation file
    try:
        annotationfile = os.path.abspath(args[args.index("--annotation") + 1])
    except IndexError:
        error("Missing input for --annotation. Annotation file must be specified")
    if not os.path.isfile(annotationfile):
        error("The file specified for --annotation does not exist")
    annotationfile = _apply_cosmic_license(args, annotationfile)  # COSMIC licence gate
    annotationfile = _merge_default_intogen(annotationfile)  # IntOGen (CC0) default-on
    return _sort_annotation(annotationfile)  # sort input annotation file


def _tag_personal_annotation(fname: str, outfname) -> str:
    """Tags the fourth column of a BED file as personal and writes the result to 
    a new file.

    Modifies the annotation name in the fourth column by appending '_personal',
    replaces spaces with tabs, and updates commas in the annotation name. Raises
    an error if tagging fails. A gzip- or bgzip-compressed file (told by its magic
    bytes, whatever its name) is first decompressed beside outfname: the tagging
    reads plain text, and a compressed file used to reach the sort garbled.

    Args:
        fname: Path to the input BED file, plain or gzip/bgzip-compressed.
        outfname: Path where the tagged BED file will be written.

    Returns:
        The path to the tagged BED file.

    Raises:
        SystemExit: If decompressing or tagging fails.
    """
    try:
        with open(fname, "rb") as fh:
            compressed = fh.read(2) == b"\x1f\x8b"
    except OSError:
        compressed = False  # unreadable: awk says so below, as before
    if compressed:  # bgzip writes gzip members, so gzip reads both
        import gzip
        import zlib

        plain = os.path.join(os.path.dirname(outfname), "personal.decompressed.bed")
        try:
            with gzip.open(fname, "rb") as src, open(plain, "wb") as dst:
                shutil.copyfileobj(src, dst)
        except (OSError, EOFError, zlib.error) as e:
            error(f"Decompressing personal annotation file failed: {e}")
        fname = plain
    code = subprocess.call(
        f"awk '$4 = $4\"_personal\"' {fname} | sed \"s/ /\t/g\" | sed "
        f"\"s/,/_personal,/g\" > {outfname}", 
        shell=True,
    )
    if code != 0:
        error("Tagging personal annotation file failed")
    assert os.path.isfile(outfname)
    return outfname

def _process_personal_annotation(personal_annotationfile: str, annotationfile: str) -> str:
    """Integrates personal and reference annotation files into a single sorted 
    and compressed BED file.

    Decompresses and tags the personal annotation file, merges it with the reference 
    annotation file if present, sorts the combined file, compresses it, and returns 
    the path to the final file. Raises an error if any step fails.

    Args:
        personal_annotationfile: Path to the personal annotation BED file.
        annotationfile: Path to the reference annotation BED file.

    Returns:
        The path to the sorted and compressed combined annotation file.

    Raises:
        SystemExit: If decompression, tagging, concatenation, sorting, or 
            compression fails.
    """
    # Read-only-safe: build the merged personal+reference annotation entirely in a
    # per-invocation temp dir, never next to the (possibly read-only) inputs (#97).
    import tempfile

    tmpdir = tempfile.mkdtemp(prefix="crisprme_pannot_", dir=_writable_tmp_base())
    _ANNOTATION_TMPDIRS.append(tmpdir)
    pannotation_tag = _tag_personal_annotation(
        personal_annotationfile, os.path.join(tmpdir, "personal.tag.bed")
    )
    concat_annotationfile = os.path.join(tmpdir, "annotation+personal.bed")
    if annotationfile == os.path.join(script_path, "vuoto.txt"):
        concat_annotationfile = _mv_file(pannotation_tag, concat_annotationfile)
    else:  # concatenate personal and annotation file
        concat_annotationfile = _cat_files(
            annotationfile, pannotation_tag, concat_annotationfile
        )
    # sort the concatenated annotation, then bgzip to annotation+personal.bed.gz
    concat_sorted = _sort_bed(
        concat_annotationfile, os.path.join(tmpdir, "annotation+personal.sorted.bed")
    )
    concat_annotationfile = _mv_file(concat_sorted, concat_annotationfile)
    result = _compress_file(concat_annotationfile)  # temp annotation+personal.bed.gz
    assert os.path.isfile(result)
    return result
    

def _check_personal_annotation(args: List[str], annotationfile: str, personal_annotation: bool) -> str:
    """Retrieves and processes the personal annotation file if specified.

    Checks for the --personal_annotation argument, validates the file, and integrates 
    it with the reference annotation file. Returns the processed annotation file path, 
    or the original annotation file if no personal annotation is provided.

    Args:
        args: List of command-line arguments.
        annotationfile: Path to the reference annotation file.
        personal_annotation: Boolean indicating if personal annotation is required.

    Returns:
        The path to the processed annotation file.

    Raises:
        SystemExit: If the --personal_annotation argument is required but missing, 
            or the specified file does not exist.
    """
    if not personal_annotation:
        return annotationfile
    try:
        personal_annotationfile = os.path.abspath(args[args.index("--personal_annotation") + 1])
    except IndexError:
        error("Missing input for --personal_annotation. Annotation file must be specified")
    if not os.path.isfile(personal_annotationfile):
        error("The file specified for --personal_annotation does not exist")
    if annotationfile.endswith(".gz"):  # the sorted --annotation, in its own temp dir:
        # concatenated as plain text, and bgzip -f has removed the plain copy
        annotationfile = _decompress_file(annotationfile, annotationfile[:-3])
    return _process_personal_annotation(personal_annotationfile, annotationfile)

def _check_samples_ids(args: List[str], variant: bool) -> str:
    """Retrieves and validates the samples ID file from command-line arguments.

    Ensures the --samplesID argument is provided and points to an existing file 
    if variant-aware search is enabled. Returns a mock file if variant is not used. 
    Raises an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        variant: Boolean indicating if variant-aware search is enabled.

    Returns:
        The absolute path to the samples ID file, or a mock file if variant is False.

    Raises:
        SystemExit: If the --samplesID argument is missing or the specified file 
            does not exist.
    """
    if variant and "--samplesID" not in args:
        # A sites-only / aggregate variant index (e.g. the "mega" all-source panel)
        # has NO per-sample roster: its per-dataset allele frequencies come from the
        # Tier-0 registry (registry_<vcf>/), not a samplesID. Allow the search to
        # proceed with the empty mock sample set rather than hard-failing; the report
        # still gets per-dataset AF from the registry, just no per-individual columns.
        # (_samples_list_for_search then takes the list of a dataset that has one.)
        return os.path.join(script_path, "vuoto.txt")
    if not variant and "--samplesID" in args:
        error("Missing --samplesID selected, but missing --vcf argument")
    if not variant:  # use mock file for samples if variant not used
        return os.path.join(script_path, "vuoto.txt")
    try:
        samplefile = os.path.abspath(args[args.index("--samplesID") + 1])
    except IndexError:
        error("Missing input for --samplesID. Samples file must be specified")
        exit(1)
    if not os.path.isfile(samplefile):
        error("The file specified for --samplesID does not exist")
    return samplefile

def _samples_list_for_search(vcf_list: str) -> List[str]:
    """The samples lists a variant search given no --samplesID takes.

    A dataset's list, samplesIDs/<dataset>.samplesID.txt, comes with its index download and
    is what the flag would name: with one, the search has its by-sample and population
    tables, as with the flag. Returns those of its datasets, each once, and says so. With
    none, returns none, and the search runs without those tables, as a sites-only panel does.
    Nothing is written: _write_samples_list writes the listing the search reads, in the
    output folder once the pre-flight has passed (a refused search leaves the folder empty,
    and the corrected command, with the same --output, runs).
    """
    names = [os.path.basename(os.path.normpath(d)) for d in
             resolve_vcf_dataset_dirs(vcf_list, current_working_directory)]
    found = [f"{name}.samplesID.txt" for name in dict.fromkeys(names)
             if os.path.isfile(os.path.join(current_working_directory, "samplesIDs",
                                            f"{name}.samplesID.txt"))]
    if not found:
        sys.stderr.write(
            "WARNING: variant-aware search without --samplesID, and no samplesIDs/<dataset>"
            ".samplesID.txt to take: using an empty sample set. Per-dataset allele frequencies "
            "still come from the registry; the by-sample and population tables stay empty "
            "(correct for an aggregate/sites-only index such as the mega all-source panel; on a "
            "genotyped index, pass --samplesID with its sample list to get them).\n"
        )
        return []
    print(f"[complete-search] no --samplesID given: using {', '.join(found)} from samplesIDs/.",
          flush=True)
    return found


def _write_samples_list(folder: str, names: List[str]) -> str:
    """Writes ``folder``/.list_samplesID.txt, a listing of the samples lists ``names`` (one
    a line, as --samplesID names one), and returns its path."""
    listing = os.path.join(folder, ".list_samplesID.txt")
    with open(listing, "w") as fh:
        fh.write("".join(f"{name}\n" for name in names))
    return listing


def _check_gene_annotation(args: List[str], geneann: bool) -> str:
    """Retrieves and validates the gene annotation file from command-line arguments.

    Ensures the --gene_annotation argument is provided and points to an existing file, 
    or returns a mock file if not specified. Raises an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        geneann: Boolean indicating if gene annotation is required.

    Returns:
        The absolute path to the gene annotation file, or a mock file if gene 
            annotation is not required.

    Raises:
        SystemExit: If the --gene_annotation argument is required but missing, 
            or the specified file does not exist.
    """
    if not geneann:
        return os.path.join(script_path, "vuoto.txt")
    try:
        gene_annotation = os.path.abspath(args[args.index("--gene_annotation") + 1])
    except IndexError:
        error("Missing input for --gene_annotation. Gene annotation file must be specified")
    if not os.path.isfile(gene_annotation):
        error("The file specified for --gene_annotation does not exist")
    # Sort (and bgzip/tabix) the gene annotation the same way --annotation is
    # handled. Previously this only compressed the file, so an unsorted BED
    # broke downstream processing (FDA item 4/5). _sort_annotation accepts both
    # plain .bed and bgzipped .bed.gz inputs.
    return _sort_annotation(gene_annotation)  # sort input gene annotation file

def _check_mm(args: List[str]) -> int:
    """Retrieves and validates the number of mismatches from command-line arguments.

    Ensures the --mm argument is provided and is a non-negative integer. Raises 
    an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.

    Returns:
        The number of mismatches as an integer.

    Raises:
        SystemExit: If the --mm argument is missing or the value is negative.
    """
    try:
        mm = int(args[args.index("--mm") + 1])
    except IndexError:
        error("Missing input for --mm. Mismatches number must be specified")
    if mm < 0:
        error("Invalid number of mismatches specified")
    return mm

# The default search budget (decision of 2026-11-08): given neither --bDNA nor --bRNA, a search
# takes one DNA and one RNA bulge -- complete-search (bounded by the bulges an index it can use
# or build holds), assembly-search, and the web form's simple and Advanced modes alike (the
# Advanced panel offers up to 2 of each, MAX_BULGES - 1 in pages_utils). 4 mismatches + 1 + 1 is
# the default --max-total-edits, 6.
DEFAULT_BULGES = 1


def _check_bdna(args: List[str], bdna: bool) -> int:
    """Retrieves and validates the number of DNA bulges from command-line arguments.

    Ensures the --bDNA argument is provided and is a non-negative integer. Raises 
    an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        bdna: Boolean indicating if DNA bulges are required.

    Returns:
        The number of DNA bulges as an integer.

    Raises:
        SystemExit: If the --bDNA argument is missing or the value is negative.
    """
    if not bdna:
        return 0
    try:
        bDNA = int(args[args.index("--bDNA") + 1])
    except IndexError:
        error("Missing input for --bDNA. DNA bulges number must be specified")
    if bDNA < 0:
        error("Invalid number of DNA bulges specified")
    return bDNA

def _check_brna(args: List[str], brna: bool) -> int:
    """Retrieves and validates the number of RNA bulges from command-line arguments.

    Ensures the --bRNA argument is provided and is a non-negative integer. Raises 
    an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        brna: Boolean indicating if RNA bulges are required.

    Returns:
        The number of RNA bulges as an integer.

    Raises:
        SystemExit: If the --bRNA argument is missing or the value is negative.
    """
    if not brna:
        return 0
    try:
        bRNA = int(args[args.index("--bRNA") + 1])
    except IndexError:
        error("Missing input for --bRNA. RNA bulges number must be specified")
    if bRNA < 0:
        error("Invalid number of RNA bulges specified")
    return bRNA

def _check_merge(args: List[str], merge: bool) -> int:
    """Retrieves and validates the merge threshold from command-line arguments.

    Ensures the --merge argument is provided and is a non-negative integer. 
    Returns a default value if not specified. Raises an error if the argument is 
    missing or invalid.

    Args:
        args: List of command-line arguments.
        merge: Boolean indicating if merge threshold is required.

    Returns:
        The merge threshold as an integer.

    Raises:
        SystemExit: If the --merge argument is missing or the value is negative.
    """
    if not merge:
        return 3
    try:
        merge_t = int(args[args.index("--merge") + 1])
    except IndexError:
        error("Missing input for --merge. Merge threshold must be specified")
    if merge_t < 0:
        error("Invalid merge threshold specified")
    return merge_t

def _check_sorting_criteria_scoring(args: List[str], sorting_criteria: bool) -> str:
    """Retrieves and validates the sorting criteria for scoring from command-line 
    arguments.

    Ensures the --sorting-criteria-scoring argument is provided, contains valid 
    and non-repeated criteria, and does not exceed the allowed number of criteria. 
    Raises an error if the argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        sorting_criteria: Boolean indicating if sorting criteria for scoring is 
            required.

    Returns:
        The sorting criteria for scoring as a comma-separated string.

    Raises:
        SystemExit: If the --sorting-criteria-scoring argument is missing, contains 
            forbidden or repeated criteria, or exceeds the allowed number of criteria.
    """
    if not sorting_criteria:
        # what the CFD and CRISPR-Bulge merges have used: --sorting-criteria's default (they
        # took --sorting-criteria, whatever this flag said, until 2.10.0: wset N1)
        return "mm+bulges,mm"
    try:
        sorting_criteria_scoring = args[args.index("--sorting-criteria-scoring") + 1]
    except IndexError:
        error(
            "Missing input for --sorting-criteria-scoring. Sorting criteria "
            "(scoring) must be specified"
        )
    if len(sorting_criteria_scoring.split(",")) > len(
        set(sorting_criteria_scoring.split(","))
    ):
        error("Repeated sorting criteria (scoring)\n")
    if len(sorting_criteria_scoring.split(",")) > 3:
        error("Forbidden or repeated sorting criteria (scoring)\n")
    if any(
        c not in ["mm+bulges", "mm", "bulges"]
        for c in sorting_criteria_scoring.split(",")
    ):
        error("Forbidden sorting criteria (scoring) selected\n")
    return sorting_criteria_scoring

def _check_sorting_criteria(args: List[str], sorting_criteria: bool) -> str:
    """Retrieves and validates the sorting criteria from command-line arguments.

    Ensures the --sorting-criteria argument is provided, contains valid and non-repeated 
    criteria, and does not exceed the allowed number of criteria. Raises an error if the 
    argument is missing or invalid.

    Args:
        args: List of command-line arguments.
        sorting_criteria: Boolean indicating if sorting criteria is required.

    Returns:
        The sorting criteria as a comma-separated string.

    Raises:
        SystemExit: If the --sorting-criteria argument is missing, contains forbidden
            or repeated criteria, or exceeds the allowed number of criteria.
    """
    if not sorting_criteria:
        # Match the web default and this flag's documented default ('mm+bulges,mm'):
        # the fewest/total tie-break uses mm+bulges then mm, so CLI and web rank tied
        # targets identically. Previously this returned only 'mm+bulges', disagreeing
        # with both the web (main_page) and this command's own --help.
        return "mm+bulges,mm"
    try:
        sorting_criteria_fewest = args[args.index("--sorting-criteria") + 1]
    except IndexError:
        error(
            "Missing input for --sorting-criteria. Sorting criteria "
            "must be specified"
        )
    if len(sorting_criteria_fewest.split(",")) > len(
        set(sorting_criteria_fewest.split(","))
    ):
        error("Repeated sorting criteria\n")
    if len(sorting_criteria_fewest.split(",")) > 3:
        error("Forbidden or repeated sorting criteria\n")
    if any(
        c not in ["mm+bulges", "mm", "bulges"]
        for c in sorting_criteria_fewest.split(",")
    ):
        error("Forbidden sorting criteria selected\n")
    return sorting_criteria_fewest

def _check_sites_only_guard(args: List[str]) -> int:
    """The bits of the sites-only density guard (sites_only_guard.py): of a sites-only
    dataset, the candidates whose window spells 2^bits sequences or more are withheld from
    its SNP and indel post-analysis, their regions listed. On by default
    (window_density.SITES_ONLY_GUARD_BITS, 20); --sites-only-density-guard N sets it,
    --no-sites-only-density-guard turns it off (-1). Read before the output folder is
    made, as the other input errors."""
    import window_density as _wd

    if "--sites-only-density-guard" in args and "--no-sites-only-density-guard" in args:
        error("--sites-only-density-guard and --no-sites-only-density-guard are mutually "
              "exclusive")
    if "--no-sites-only-density-guard" in args:
        return -1
    if "--sites-only-density-guard" not in args:
        return _wd.SITES_ONLY_GUARD_BITS
    try:
        bits = int(args[args.index("--sites-only-density-guard") + 1])
    except (IndexError, ValueError):
        error("Please provide a whole number of bits for --sites-only-density-guard "
              "(e.g. 20: windows of 2^20 sequences or more)")
    if not 1 <= bits <= 64:
        error("--sites-only-density-guard takes 1 to 64 bits (20 by default); "
              "--no-sites-only-density-guard turns it off")
    return bits


def _check_output(args: List[str]) -> str:
    """Retrieves and validates the output folder from command-line arguments.

    Ensures the --output argument is provided and points to a valid directory. 
    Raises an error if the argument is missing, the folder does not exist, or is 
    not empty.

    Args:
        args: List of command-line arguments.

    Returns:
        The absolute path to the output folder.

    Raises:
        SystemExit: If the --output argument is missing, the folder does not exist, 
            or is not empty.
    """
    try:
        outputfolder = os.path.join(
            current_working_directory, CRISPRMEDIRS[1], args[args.index("--output") + 1]
        )
    except IndexError:
        error("Missing input for --output. Output folder must be specified")
    if os.path.isdir(outputfolder):  # check whether the folder is present or not
        if is_folder_empty(outputfolder):  # if present check if not empty
            error(
                f"Output folder {outputfolder} not empty!Select another "
                "output folder for the current CRISPRme run.If the previous "
                "run using the following folder threw an error, please delete "
                f"{outputfolder} before running a new CRISPRme search."
            )
    else:  # old folder doesn't exist, create it
        try:
            os.makedirs(outputfolder)
        except OSError as e:
            _unwritable(outputfolder, e)
    if not os.path.isdir(outputfolder):
        error("The folder specified for --output does not exist")
    return outputfolder

def _check_threads(args: List[str], threads: bool) -> int:
    """Retrieves and validates the number of threads from command-line arguments.

    Ensures the --thread argument is provided and is a positive integer. Returns 
    a default value if not specified. Raises an error if the argument is missing 
    or invalid.

    Args:
        args: List of command-line arguments.
        threads: Boolean indicating if the number of threads is specified.

    Returns:
        The number of threads as an integer.

    Raises:
        SystemExit: If the --thread argument is missing or the value is less than 1.
    """
    if not threads:
        return 8  # default use 8 threads
    try:
        thread = int(args[args.index("--thread") + 1])
    except IndexError:
        error("Missing input for --thread. Number of threads must be specified")
    if thread < 1:
        error("Invalid number of threads specified")
    return thread

# App-wide bulge ceiling (usable bulges = MAX_BULGES - 1), matching pages_utils.MAX_BULGES.
# A reference index up to this depth is buildable on demand from the shipped raw genome.
MAX_BULGES = 3


def _recorded_three_prime(index_dir: str) -> "Optional[bool]":
    """Whether index ``index_dir`` was built for a 3' PAM, as the header of its .bin files
    records it (index format 2), else as its .pam_build does ("<name> <seq_len> <pam_pos>",
    pam_pos < 0 for a 5' PAM); None without a usable one."""
    five_prime = index_fit.built_five_prime(index_dir)
    if five_prime is not None:
        return not five_prime
    try:
        with open(os.path.join(index_dir, ".pam_build")) as fh:
            pos = int(fh.readline().split()[-1])
    except (OSError, ValueError, IndexError):
        return None
    return None if pos == 0 else pos > 0


def _side_serves(index_dir: str, pam: str, motif: str, three_prime: bool) -> bool:
    """Whether index ``index_dir``, of PAM ``pam``, was built for the side of the guide where
    a search for ``motif`` (a 3' PAM with ``three_prime``) puts its PAM, as the search
    script's _resolve_index_dir takes it: as its name says (since 2.10.0), else as the header
    of its .bin files records (index format 2), else its .pam_build; without any, any side
    for a dedicated index of the search's PAM, and 3' for an all-N one, or a dedicated one
    of a PAM that holds the search's (index_fit.pam_holds), at the published widths, 3 and
    8, or an all-N one under the search PAM's own name (a search before 2.8.1 built one of
    another width from a 5' PAM file with no record)."""
    parsed = index_fit.parse_index_name(index_dir)
    if parsed and parsed[4]:  # a name that says its side (since 2.10.0)
        return (parsed[4] == 3) == three_prime
    recorded = _recorded_three_prime(index_dir)
    if recorded is not None:
        return recorded == three_prime
    if pam == motif and (not pam or set(pam) != {"N"}):
        return True
    return three_prime and (pam == motif or len(pam) in (3, 8))


def _installed_index_bulge_cap(motif: str, genome: str, is_variant: bool,
                               prune: bool = False, three_prime: bool = True,
                               guide_len: int = 0, index_path: str = "_",
                               genomedir: str = "") -> int:
    """Bulge depth a search can REACH for this PAM motif + genome (mirrors the web's
    pages_utils.reference_bulge_capacity/index_max_bulges cap without web dependencies).

    Index folders are named ``<motif>_<N>_<genome>`` (reference) or
    ``<motif>_<N>_<genome>+<enriched>`` (variant); the usable bulge count is N-1 (the +1
    covers alignments that start with a gap). A pamless all-N index of the same length
    serves any PAM on the side it was built for (_side_serves; 3' without a record); a
    wider one serves only under ``prune`` (--prune-pam) and only a 3' PAM
    (``three_prime``), and so does a dedicated index of a PAM that holds the motif
    (index_fit.pam_serves), exactly as the search shell decides. A search prunes by itself
    when only such an index serves it (_prune_on_its_own), so complete-search passes
    ``prune`` for the bulges it can reach. ``guide_len`` is the search's
    guide length: an index built for a shorter guide serves it with fewer bulges, or none
    (index_fit). ``index_path`` is the search's --index-path: the library a search reads its
    reference index from in place of the working directory's, and a variant index from
    beside it (the search script's ref_lib and _variant_index); ``genomedir`` its --genome
    folder, wherever it is, whose FASTA files make a reference index buildable
    (Genomes/<genome> without one).

    The REFERENCE and VARIANT terms are ASYMMETRIC:
      * REFERENCE: the larger of the installed reference index depth and -- when the raw
        genome ``Genomes/<genome>/`` is present (has FASTA chromosome files) -- the app
        ceiling ``MAX_BULGES - 1``, because a reference index up to that depth is buildable
        on demand from the shipped raw genome (the search shell already builds it under an
        mkdir lock). This is the fix for the dict-less bug where a variant tarball ships no
        reference index, so a fresh-install variant complete-search silently derived 0
        bulges even though the raw genome IS shipped and a bmax=2 reference is buildable.
        Not under --index-path, whose library alone a search reads the reference index
        from, and never builds into: there it stops when the library holds none, so a
        default of 1 bulge from an index it would not build stopped the search (plan 4.8
        RV2-5).
      * VARIANT: STRICTLY the installed variant index (index_max_bulges(...,dataset)); a
        variant/indel index can NOT be built dict-less (its source VCFs are not shipped),
        so this term is never relaxed to a buildable ceiling.

    Returns 0 when no index can supply bulges and no raw genome is present, so the caller
    leaves the search bulge-free rather than forcing an impossible build. Best-effort: any
    error -> 0.
    """
    try:
        given = bool(index_path) and index_path != "_"
        ref_libs = ([index_path] if given
                    else [os.path.join(current_working_directory, "genome_library")])
        if not motif or not genome:
            return 0
        # A directory is <PAM>_<N>_<genome>. It serves this search when its PAM is
        # the requested motif, or is all-N of the same width, or -- under --prune-pam --
        # a dedicated PAM that holds the motif, or, for a 3' PAM only, all-N and wider: a
        # stored flank of width K serves a shorter 3' PAM by N-padding it, and the engine
        # refuses a shorter 5' PAM (index_fit.pam_serves).
        # An index serves only a PAM on the side it was built for, which its name says
        # (since 2.10.0), else the header of its .bin files (index format 2), else its
        # .pam_build ("<name> <seq_len> <pam_pos>", pam_pos < 0 for 5'); without any, a
        # dedicated index of the motif any, and another a 3' PAM at widths 3 and 8, or an
        # all-N one of its own name (_side_serves).
        # These are the search shell's rules (_resolve_index_dir in
        # PostProcess/submit_job_automated_new_multiple_vcfs.sh); the two must not
        # disagree about the same directory, or the derived default bulges come from
        # an index the search then does not use.
        suffix = f"_{genome}"

        def _pam_serves(pam: str, index_dir: str) -> bool:
            return (index_fit.pam_serves(pam, motif, prune, three_prime) is not None
                    and _side_serves(index_dir, pam, motif, three_prime))

        def _scan(want_plus: bool) -> int:
            best = 0
            for lib in (_variant_libraries(index_path if given else "_") if want_plus
                        else ref_libs):
                for d in _listdir(lib):
                    if not os.path.isdir(os.path.join(lib, d)) or d.endswith("_INDELS"):
                        continue
                    # <PAM>_<N>_<genome>[+<dataset>], or the 2.10.0 form that carries the
                    # guide length and the side (index_fit.parse_index_name)
                    parsed = index_fit.parse_index_name(d)
                    if not parsed or want_plus != ("+" in parsed[2]):
                        continue
                    pam, n, rest = parsed[:3]
                    if rest.partition("+")[0] != genome:
                        continue
                    if not _pam_serves(pam, os.path.join(lib, d)):
                        continue
                    best = max(best, index_fit.bulge_cap(
                        index_fit.built_guide_len(os.path.join(lib, d)), n, guide_len))
            return best

        # REFERENCE term: installed reference index OR buildable-from-raw-genome ceiling
        # (none under --index-path: a search builds no index into that library).
        ref_installed = _scan(want_plus=False)
        raw = genomedir or os.path.join(current_working_directory, "Genomes", genome)
        ref_buildable = 0
        try:
            if not given and os.path.isdir(raw) and any(
                f.endswith((".fa", ".fasta")) for f in os.listdir(raw)
            ):
                ref_buildable = MAX_BULGES - 1
        except OSError:
            ref_buildable = 0
        ref_cap = max(ref_installed, ref_buildable)
        if not is_variant:
            return ref_cap
        # VARIANT search also needs the (SHIPPED, non-buildable) variant index.
        return min(ref_cap, _scan(want_plus=True))
    except Exception:
        return 0


# The pipeline prints this line just before it builds the reference index itself
# (STEP 2.1 of submit_job_automated_new_multiple_vcfs.sh); a run that finds the index
# built, by an earlier run or by one that started together, says "Reference index
# present (<index>)" instead.
_BUILT_REFERENCE_INDEX_LINE = "Indexing reference genome"


def _index_serves_search(index: str, genome: str, motif: str, want: int, prune: bool,
                         three_prime: bool) -> bool:
    """Whether the pipeline's _resolve_index_dir (submit_job_automated_new_multiple_vcfs.sh)
    could take the index folder named `index`, locked or not, for a search of `genome`
    with the PAM `motif` that needs `want` (its bulges + 1): `<PAM>_<N>_<genome>` with N
    at least `want`, and a PAM that is the motif, or all-N of its width, or under
    --prune-pam a dedicated PAM that holds the motif, or all-N and wider for a 3' PAM
    (index_fit.pam_serves)."""
    parsed = index_fit.parse_index_name(index)  # either form of the name
    if not parsed or parsed[2] != genome or parsed[1] < want:
        return False
    if parsed[4] and (parsed[4] == 3) != three_prime:  # a name that says its side
        return False
    return index_fit.pam_serves(parsed[0], motif, prune, three_prime) is not None


def _variant_index_elsewhere(index_path: str, genome: str, datasets: List[str]) -> List[str]:
    """Of ``datasets``, those whose variant index (<PAM>_<N>_<genome>+<dataset>, either form
    of the name) the --index-path library ``index_path`` holds ("_": none)."""
    if index_path == "_":
        return []
    held = set()
    for d in _listdir(index_path):
        parsed = index_fit.parse_index_name(d)
        if parsed and not d.endswith("_INDELS") and "+" in parsed[2]:
            ref, _plus, dataset = parsed[2].partition("+")
            if ref == genome:
                held.add(dataset)
    return [d for d in datasets if d in held]


def _refuse_no_reference_index(index_path: str, genome: str, motif: str, want: int, prune: bool,
                               three_prime: bool, guide_len: int, bdna: int, brna: int,
                               vcf_dirs: List[str]) -> None:
    """Stops, before anything is done, a variant search with bulges under --index-path that
    would enrich a dataset first and whose library holds no reference index that serves it
    (_index_the_search_takes). The search script stops there ("no matching reference index
    under --index-path", with what the library holds), but only after its STEP 1, the
    enrichment: hours on hg38, for nothing (IDX-17 e). A reference search, or a variant one
    with nothing to enrich, reaches that refusal at once, and says more: left to it; so is a
    library where a run builds an index (its lock), which the search script waits for."""
    def _enriched_first(vdir: str) -> bool:
        dataset = f"{genome}+{os.path.basename(os.path.normpath(vdir))}"
        return (not os.path.isdir(os.path.join(current_working_directory, "Genomes", dataset))
                and any(f.endswith(".vcf.gz") for f in _listdir(vdir))
                and not _index_the_search_takes(_variant_libraries(index_path), motif, dataset,
                                                want, prune, three_prime, guide_len, bdna, brna,
                                                True))

    if not any(_enriched_first(vdir) for vdir in vcf_dirs):
        return
    if _index_the_search_takes([index_path], motif, genome, want, prune, three_prime,
                               guide_len, bdna, brna, False):
        return
    if any(d.endswith(f"_{genome}.lock") for d in _listdir(index_path)):
        return
    # (the indexes published are of N = 3, as _refuse_no_variant_index says, and since
    # 2.10.0 named for their guide length and side, as a build names them)
    error(
        f"No reference index under --index-path {index_path} serves this search (genome "
        f"{genome}, PAM {motif}, {bdna} DNA and {brna} RNA bulge(s)), and a search builds "
        f"none there: it would stop on that after enriching the genome with the dataset's "
        f"variants (hours on a human genome). Install one in that library (crisprme.py "
        f"download --what index --index-name "
        f"{index_fit.index_name(motif, max(want, 3), genome, guide_len, three_prime)} if it is "
        f"published, or crisprme.py build-index-only), or run "
        f"without --index-path, where a search takes an index of the working directory's "
        f"library, pruned to this PAM where only such a one serves it, and builds one from "
        f"the genome where none does (a search of the "
        f"reference genome alone, with --index-path, says what that library holds)"
    )


def _refuse_no_variant_index(vcf_dirs: List[str], genome: str, motif: str, bdna: int, brna: int,
                             prune: bool, three_prime: bool, guide_len: int,
                             index_path: str) -> None:
    """Stops a variant search when, for a dataset whose dictionaries are installed (the
    check below says what to do about those), no installed variant index serves it and
    nothing here can build one: no VCFs, no enriched genome. The search script stops there
    too, for a search the web launches (_refuse_no_variant_index in
    submit_job_automated_new_multiple_vcfs.sh, with the same words): here it stops before
    the pre-flight's '[OK] source VCFs not required', and the run writes nothing.
    """
    dicts = os.path.join(current_working_directory, "Dictionaries")
    want = max(bdna, brna) + 1
    libs = _variant_libraries(index_path)
    for vdir in vcf_dirs:
        vcf = os.path.basename(os.path.normpath(vdir))
        dataset = f"{genome}+{vcf}"
        if (os.path.isdir(os.path.join(current_working_directory, "Genomes", dataset))
                or any(f.endswith(".vcf.gz") for f in _listdir(vdir))
                or not (os.path.isdir(os.path.join(dicts, f"dictionaries_{vcf}"))
                        or os.path.isdir(os.path.join(dicts, f"registry_{vcf}")))
                or not os.path.isdir(os.path.join(dicts, f"log_indels_{vcf}"))):
            continue
        have, fewer, wider = [], "", ""

        def _serves(index: str, wide: bool) -> bool:
            name = os.path.basename(index)
            return (_index_serves_search(name, dataset, motif, want, wide, three_prime)
                    and not os.path.isdir(index + ".lock")
                    and any(f.endswith(".bin") for f in _listdir(index))
                    and _side_serves(index, index_fit.index_pam(name), motif, three_prime)
                    and index_fit.fits(index_fit.built_guide_len(index),
                                       index_fit.parse_index_name(name)[1], guide_len, bdna,
                                       brna))

        indexes = [os.path.join(lib, d) for lib in libs for d in sorted(_listdir(lib))
                   if d.endswith(f"_{dataset}") and os.path.isdir(os.path.join(lib, d))]
        if any(_serves(index, prune) for index in indexes):
            continue
        for index in indexes:
            name = os.path.basename(index)
            parsed = index_fit.parse_index_name(name)
            if not parsed or parsed[2] != dataset:
                continue
            pam, n = parsed[:2]
            built = index_fit.built_guide_len(index)
            have.append(f"{name} (up to {int(n) - 1} bulge(s) of each type"
                        + (f", built for a {built}-nt guide" if built else "") + ")")
            if pam == motif and 1 < int(n) < want:
                fewer = (f"{name} holds this PAM with up to {int(n) - 1} bulge(s) of each type: "
                         f"search with no more. ")
        # (a search prunes by itself where the engine can: _prune_on_its_own)
        served = [] if prune else [index for index in indexes if _serves(index, True)]
        if served:
            wider = (f"{os.path.basename(served[0])} serves it pruned to this PAM at leaf time "
                     f"(--prune-pam), which the installed CRISPRitz cannot do: install a "
                     f"CRISPRitz build that supports --prune-pam (CRISPRme pins one). ")
        # (the search script's _say_wider_flank: a 5' PAM is read off a flank of its width)
        flank = ""
        for index in ([] if three_prime else indexes):
            parsed = index_fit.parse_index_name(os.path.basename(index))
            if (parsed and parsed[2] == dataset and set(parsed[0]) == {"N"}
                    and len(parsed[0]) > len(motif)):
                flank += (f"{os.path.basename(index)} is a PAM-less index whose flank is "
                          f"{len(parsed[0])} nt, and {motif} is a 5' PAM of {len(motif)} nt: a "
                          f"5' PAM is read off a flank of its own width only, so this search "
                          f"needs {'N' * len(motif)}_{want}_{dataset} or {motif}_{want}_{dataset}, "
                          f"built for a 5' PAM. ")
        error(
            f"no variant index here serves this search (genome {genome}, dataset {vcf}, PAM "
            f"{motif}, {bdna} DNA and {brna} RNA bulge(s), a {guide_len}-nt guide), and none can "
            f"be built: neither its VCFs (VCFs/{vcf}) nor its enriched genome (Genomes/{dataset}) "
            f"is installed. Variant indexes installed for {vcf}: {', '.join(have) or 'none'}. "
            f"{fewer}{wider}{flank}To install one: crisprme.py download --what index --index-name "
            f"{index_fit.index_name(motif, max(want, 3), dataset, guide_len, three_prime)} if it "
            f"is published, or crisprme.py build-index-only with the dataset's VCFs "
            f"(docs/PRECOMPUTED_INDEXES.md)."
        )


def _refuse_mixed_builds(vcf_dirs: List[str], genome: str, motif: str, bdna: int, brna: int,
                         prune: bool, three_prime: bool, guide_len: int,
                         index_path: str, genome_dir: "Optional[str]" = None) -> None:
    """Stops a variant search, before anything is written, where the variant index it takes
    for a dataset (_index_the_search_takes, as the search script takes it) was built from
    another enrichment than the one its Dictionaries in the working directory come from: an
    index of CRISPRme 2.8.1 beside the Dictionaries a download of 2.10.0 put in place of its
    own, or the other way (index_dictionaries.refusal, which tells the two builds by their
    fake-indel windows); and where the dataset's enrichment in place, which the search reads
    (_enrichment_the_search_reads: a search with no bulges scans it in place of that index,
    of the genome folder ``genome_dir``; a search builds an index it lacks from it), is of
    another build than those Dictionaries (index_dictionaries.enrichment_refusal: 2.8.1's
    enrichment of a panel, left beside an index of 2.10.0 and its Dictionaries in a data folder
    upgraded from 2.8.1, the PP-14 review, round 3: A3-PP14-1). The search script refuses both
    too, for a search the web launches."""
    import index_dictionaries

    want = max(bdna, brna) + 1
    libs = _variant_libraries(index_path)
    for vdir in vcf_dirs:
        vcf = os.path.basename(os.path.normpath(vdir))
        index = _index_the_search_takes(libs, motif, f"{genome}+{vcf}", want, prune,
                                        three_prime, guide_len, bdna, brna, True)
        why = index_dictionaries.refusal(index, current_working_directory, vcf) if index \
            else None
        reads = None if why else _enrichment_the_search_reads(genome_dir, genome, vcf, bdna,
                                                               brna, index)
        if reads:
            why = index_dictionaries.enrichment_refusal(current_working_directory, genome, vcf,
                                                        reads, index_dir=index, vcf_dir=vdir)
        if why:
            error(why)


def _enrichment_the_search_reads(genome_dir: "Optional[str]", genome: str, vcf: str, bdna: int,
                                 brna: int, index: "Optional[str]") -> "Optional[str]":
    """What the search script reads of the enrichment of dataset ``vcf`` of genome ``genome`` in
    the working directory (Genomes/<genome>+<vcf>, and its fake-indel genome), where there is
    one: "scan" for a search with no bulges where it holds a FASTA of every chromosome of the
    genome folder ``genome_dir`` (the search script's _enriched_genome_whole: every <chrom>.fa
    there, as <chrom>.enriched.fa, .enriched.fasta or .fa), which it scans in place of the
    variant index; "build" where no variant index serves the search (``index`` None), which it
    builds from the enrichment, or where ``index``, in the working directory's library, lacks its
    INDELS index, which it builds from the fake-indel genome (a search builds none in the
    --index-path library); else None (index_dictionaries.enrichment_refusal reads it)."""
    enriched = os.path.join(current_working_directory, "Genomes", f"{genome}+{vcf}")
    if not bdna and not brna and genome_dir and os.path.isdir(enriched):
        chroms = [f.rsplit(".", 1)[0] for f in _listdir(genome_dir)
                  if f.endswith(".fa") and not f.startswith(".")]
        if chroms and all(any(os.path.exists(os.path.join(enriched, c + end))
                              for end in (".enriched.fa", ".enriched.fasta", ".fa"))
                          for c in chroms):
            return "scan"
    if not index:
        return "build"
    library = os.path.join(current_working_directory, "genome_library")
    try:
        here = os.path.samefile(os.path.dirname(index), library)
    except OSError:
        here = False
    return "build" if here and not os.path.isdir(index + "_INDELS") else None


def _index_the_search_takes(libs: List[str], motif: str, suffix: str, want: int, prune: bool,
                            three_prime: bool, guide_len: int, bdna: int, brna: int,
                            variant: bool) -> "Optional[str]":
    """The index the search script's _resolve_index_dir takes for this search from the first
    of ``libs`` that holds one (the variant index is read from two: _variant_libraries), or
    None: of <PAM>_<N>_<suffix> with N >= ``want``, one in an index format this install
    searches ahead of one it stops on (index_fit.unreadable_bin), then the search's PAM ahead
    of a dedicated one of a PAM that holds it, ahead of an all-N one (index_fit.pam_serves),
    then one built for this very guide, then the smallest N, then the narrowest flank, then
    the narrowest PAM, then the PAM that sorts first (index_fit.pam_breadth); the dedicated
    one under --prune-pam, an all-N one of the PAM's width, or wider under --prune-pam for a
    3' PAM; of the search's side (_side_serves); not locked, with a .bin; and fitting the
    guide (index_fit; any fits a reference search with no bulges, which opens none).
    Best-effort: None on error."""
    try:
        for lib in libs:
            best, best_key = None, None
            for d in _listdir(lib):
                index = os.path.join(lib, d)
                parsed = index_fit.parse_index_name(d)  # either form of the name
                if (not parsed or parsed[2] != suffix or parsed[1] < want
                        or d.endswith("_INDELS")
                        or not os.path.isdir(index) or os.path.isdir(index + ".lock")
                        or not any(f.endswith(".bin") for f in _listdir(index))):
                    continue
                pam, n = parsed[0], str(parsed[1])
                exact = index_fit.pam_serves(pam, motif, prune, three_prime)
                if exact is None:
                    continue
                built = index_fit.built_guide_len(index)
                if not _side_serves(index, pam, motif, three_prime) or (
                        (variant or bdna or brna)
                        and not index_fit.fits(built, int(n), guide_len, bdna, brna)):
                    continue
                # ... and of the same index under both names, the newer one
                key = (int(index_fit.unreadable_bin(index) is not None), -exact,
                       -int(not built or built == guide_len), int(n), len(pam),
                       index_fit.pam_breadth(pam), pam, -int(bool(parsed[4])))
                if best_key is None or key < best_key:
                    best, best_key = index, key
            if best:
                return best
    except Exception:
        return None
    return None


def _nuclease_of(pamfile: str) -> str:
    """The nuclease a PAM file names: all of its name after the motif, by the
    <length>-<motif>-<CasName>.txt convention, as the web reads it (pages_utils
    friendly_pam_label): the PAM-less 20bp-NNN-NO-PAM's is "NO-PAM", where complete-search
    wrote "NO" (OF-13)."""
    return "-".join(os.path.basename(pamfile).split(".")[0].split("-")[2:])


def _engine_prunes() -> bool:
    """Whether the installed CRISPRitz takes --prune-pam, as the search script tells it
    (_engine_prunes there): crispritz.py drops a flag it does not know, so its source must
    name it. True where no crispritz.py is on PATH: the search then says what is wrong."""
    engine = shutil.which("crispritz.py")
    if not engine:
        return True
    try:
        with open(engine, errors="replace") as fh:
            return "--prune-pam" in fh.read()
    except OSError:
        return True


def _prune_on_its_own(index_path: str, genome: str, vcf_dirs: List[str], motif: str,
                      want: int, three_prime: bool, guide_len: int, bdna: int,
                      brna: int) -> "Optional[str]":
    """The index for which a search prunes by itself, as if --prune-pam was given, or None:
    the search script prunes when no installed index serves it without pruning and one
    does pruned (a dedicated index of a PAM that holds the search's, or a wider all-N one;
    index_fit.pam_serves), and says so in its log ("searching with --prune-pam, as if it
    was given"), for a web search; complete-search decides the same for its own, says so on
    its console (_prune_note), and tells the script that it took the flag ("auto"). A
    variant index of each dataset first, which only the dataset's VCFs build; then the
    reference index, which a search with bulges opens, from --index-path or else the
    working directory's genome_library. Not where the engine cannot prune."""
    if not _engine_prunes():
        return None
    takes = []
    for vdir in vcf_dirs:
        dataset = f"{genome}+{os.path.basename(os.path.normpath(vdir))}"
        takes.append((_variant_libraries(index_path), dataset, True))
    if bdna or brna:
        ref_lib = (index_path if index_path != "_"
                   else os.path.join(current_working_directory, "genome_library"))
        takes.append(([ref_lib], genome, False))
    for libs, suffix, variant in takes:
        if _index_the_search_takes(libs, motif, suffix, want, False, three_prime, guide_len,
                                   bdna, brna, variant):
            continue
        pruned = _index_the_search_takes(libs, motif, suffix, want, True, three_prime,
                                         guide_len, bdna, brna, variant)
        if pruned:
            return pruned
    return None


def _prune_note(index: str, motif: str) -> str:
    """What complete-search says first of a search that prunes by itself for ``index``
    (_prune_on_its_own): which index needs it, the variant one of a dataset or the reference
    one (in a library of the PAM's own variant index and another PAM's reference index, the
    reference one alone), as the search script says it for a web search."""
    served = index_fit.parse_index_name(os.path.basename(index))[2]
    which = "variant" if "+" in served else "reference"
    return (f"NOTE [complete-search]: no installed {which} index of {served} serves PAM {motif} "
            f"unpruned, and {os.path.basename(index)} ({os.path.dirname(index)}) serves it pruned "
            f"to it at leaf time: searching with --prune-pam, as if it was given. A dedicated "
            f"{motif} {which} index is searched faster: build one with build-index-only, or "
            f"download one if it is published.")


def _wider_flank_notes(indexes: List[str], motif: str, genomedir: str) -> List[str]:
    """What a search under --prune-pam, given or taken by itself (_prune_on_its_own), should
    say of the all-N indexes ``indexes`` it reads, whose stored flank is wider than the PAM
    ``motif`` (the others: nothing), one line each: the sites such a flank cannot index
    (METHODS section 9), and, for an index built before the engine kept a target whose flank
    holds an N, the sites it misses and what serves the search whole: that index built
    again, or a dedicated index of the PAM beside it, which the search takes first
    (_index_the_search_takes). prune_flank.wider_flank_notes, which the search script runs
    for a search it prunes by itself, one the web launched."""
    return prune_flank.wider_flank_notes(indexes, motif, genomedir, "complete-search")


def _every_allele_variant_index(vcf_dirs: List[str], genome: str, index_path: str) -> bool:
    """True when a variant dataset of the search is searched on an index that codes every
    allele of a split site (CRISPRitz 2.10.0's enrichment, whose indexes are in index format
    2): one of its installed variant indexes (SNP or INDELS) is of format 2, or none is
    installed and the installed CRISPRitz builds format 2 (it will build one)."""
    libs = _variant_libraries(index_path)
    for vdir in vcf_dirs:
        dataset = f"{genome}+{os.path.basename(os.path.normpath(vdir))}"
        found = False
        for lib in libs:
            for name in sorted(_listdir(lib)):
                idx = os.path.join(lib, name)
                if not (name.endswith(f"_{dataset}") or name.endswith(f"_{dataset}_INDELS")) \
                        or not os.path.isdir(idx):
                    continue
                found = True
                if index_fit.every_allele_index(idx):
                    return True
        if not found and index_fit.engine_index_format() == 2:
            return True
    return False


def _warn_wide_bulge_budget(vcf_dirs: List[str], genome: str, index_path: str, mm: int,
                            bdna: int, brna: int, max_total_edits: int = -1) -> "Optional[str]":
    """A stdout warning (2.10.0) for a variant search allowing more than 1 DNA + 1 RNA bulge
    in alignments of more edits than --max-total-edits 3 allows (index_fit.wide_bulge_budget)
    on an index that codes every allele (_every_allele_variant_index): there the variant
    search of the densest regions grows by orders of magnitude, a cost no step after the
    search removes (the haplotype pre-check acts on the raw targets the search wrote).
    Returns the warning's text, which .Params.txt keeps (Bulge_budget_note), or None. The
    search script says it again in log_verbose.txt (index_fit.py wide-budget), a web
    search's too."""
    note = index_fit.wide_bulge_note(mm, bdna, brna, max_total_edits)
    if note is None or not _every_allele_variant_index(vcf_dirs, genome, index_path):
        return None
    print(f"WARNING [complete-search]: {note}", flush=True)
    return note


def _variant_libraries(index_path: str) -> List[str]:
    """The libraries a search reads a variant index from, in the order it reads them: the
    --index-path library (``index_path``, "_" for none), then the working directory's
    genome_library, where a search builds one (the search script's _variant_index)."""
    home = os.path.join(current_working_directory, "genome_library")
    try:
        same = index_path == "_" or os.path.samefile(index_path, home)
    except OSError:
        same = False
    return ([] if same else [index_path]) + [home]


def _listdir(folder: str) -> List[str]:
    """The names in ``folder``, none where it cannot be listed."""
    try:
        return os.listdir(folder)
    except OSError:
        return []


def _check_genome_name_is_its_own(genomedir: str, index_path: str, bulges: int = 0,
                                  pam: str = "", prune: bool = False,
                                  three_prime: bool = True, bdna: "Optional[int]" = None,
                                  brna: "Optional[int]" = None, guide_len: int = 0,
                                  cwd: str = "", command: str = "") -> bool:
    """Refuses a search that would take another genome folder's index or variant
    genomes for this one's.

    The pipeline knows a genome's index (genome_library/<PAM>_<N>_<name>) and its
    variant genomes (Genomes/<name>+<dataset>) by the genome folder's name alone,
    and takes any it finds of that name, whatever folder they were built from. A
    search with bulges, or a variant-aware one, of one folder then searched the
    sequence of another folder of the same name, with no error, or built its own
    under the names the other folder's searches take. Refused when:

    * the folder is outside Genomes/ and Genomes/<name> is another folder;
    * an index of that name in genome_library/ records (.genome_source) that it was
      built from another folder: _record_built_index_source records it in an index a
      search of a folder outside Genomes/ builds, and build-index-only in one it builds;
    * the folder is a haplotype of a personal assembly (personal_assembly.
      bundle_haplotype) given by its own path, not through the link assembly-search
      searches it through (haplotype_genome_view, named after the haplotype), and an
      index of its name that this search with bulges could take records no folder.
      Before 2.8.1 assembly-search searched each haplotype under its folder's name,
      the same for every haplotype of a bundle (genome), all on the index the first
      such search built, which a search of any of them takes.

    An index that records nothing -- of a folder in Genomes/, built by an earlier
    CRISPRme, or downloaded -- is otherwise used as before. Of a folder outside
    Genomes/, an index recorded from it before its FASTA files changed is removed, and
    the search builds it again, as for an assembly-search haplotype (not with
    --index-path, under which the pipeline builds none). Not called for a reference
    search without bulges, which scans the folder it is given. A library given with
    --index-path other than genome_library/ is not looked at: no search builds an index
    there, and its records would name folders of another working directory.

    Each message that says to rename a folder or remove an index and run the search
    again gives the search's --bDNA/--bRNA: given none, a search takes the bulges that
    the installed indexes of the folder's name allow, or Genomes/<name>/ when it can
    build one from it (_installed_index_bulge_cap), so once such an index is removed, or
    the folder renamed, the same command may run with none. Under --index-path it says
    to run without it: the pipeline builds no index there.

    Args:
        genomedir: The --genome folder, as an absolute path.
        index_path: The --index-path library, or "_" for none.
        bulges: The search's bulges (the larger of --bDNA and --bRNA); 0 for a search
            that takes no reference index.
        pam: The PAM motif; with `prune` (--prune-pam) and `three_prime` (a 3' PAM),
            which indexes of the genome's name the search could take
            (_index_serves_search).
        bdna, brna: The search's DNA and RNA bulges, given or taken by default, for the
            messages; `bulges` each when not given.
        guide_len: The search's guide length: the search takes no index that does not fit
            it (index_fit).
        cwd: The working directory whose Genomes/ and genome_library/ are looked at:
            current_working_directory by default, build-index-only's --path for it.
        command: For build-index-only, which keeps an index of the name it finds in place
            and builds one it does not find: the messages say to run that again, with no
            more.

    Returns:
        Whether to record, in the reference index this search builds, the folder it
        holds: for a folder outside Genomes/, searched without --index-path. The
        indexes of a genome in Genomes/ are left as before.
    """
    cwd = cwd or current_working_directory
    name = os.path.basename(genomedir)
    genomes = os.path.join(cwd, CRISPRMEDIRS[0])
    outside = os.path.realpath(os.path.dirname(genomedir)) != os.path.realpath(genomes)
    namesake = os.path.join(genomes, name)
    bdna = bulges if bdna is None else bdna
    brna = bulges if brna is None else brna
    rerun = "run this search again"
    if index_path != "_":
        rerun += " without --index-path"
    note = ""
    if command:
        rerun = f"run {command} again"
    elif bdna or brna:
        rerun += f"{' and' if index_path != '_' else ''} with --bDNA {bdna} --bRNA {brna}"
        note = " (given no --bDNA/--bRNA, this search may then take no bulges)"
    if outside and os.path.isdir(namesake) and os.path.realpath(namesake) != os.path.realpath(genomedir):
        error(
            f"--genome {genomedir} has the name of another genome folder, {namesake}. "
            f"A search with bulges, or with --vcf, takes the genome's index "
            f"(genome_library/<PAM>_<N>_{name}) and its variant genomes "
            f"(Genomes/{name}+<dataset>) by that name alone, so this one would search "
            f"the sequence of {namesake}, or build its own under the names that searches "
            f"of {namesake} take. If the two folders hold the same genome, search "
            f"{namesake}; otherwise give this one a name no folder in {genomes} has, and "
            f"{rerun}{note}."
        )
    if index_path != "_" and os.path.realpath(index_path) != os.path.realpath(
        os.path.join(cwd, "genome_library")
    ):
        return False
    hap = personal_assembly.bundle_haplotype(genomedir) if outside else None
    if hap is not None and name not in {
        haplotype_search_name(cwd, genomedir, h) for h in personal_assembly.HAPLOTYPES
    }:
        in_the_way = [
            (index_dir, f"holds the genome in {held}: a search takes an index by the genome "
                        f"folder's name alone, so this one would search {held}")
            for index_dir, held in foreign_index_sources(cwd, genomedir)
        ]
        if bulges:
            in_the_way += [
                (index_dir, "records no genome folder: a search takes an index by the genome "
                            "folder's name alone, and before 2.8.1 assembly-search searched "
                            "every haplotype under its folder's name, all on the index the "
                            "first such search built, so this one could search another "
                            "haplotype's sequence")
                for index_dir in unrecorded_index_dirs(cwd, genomedir)
                if _index_serves_search(os.path.basename(index_dir), name, pam, bulges + 1,
                                        prune, three_prime)
                and index_fit.fits(index_fit.built_guide_len(index_dir),
                                   int(os.path.basename(index_dir).split("_")[1]),
                                   guide_len, bdna, brna)
            ]
        assembly_search = (
            "assembly-search, which searches each haplotype on an index of its own (given no "
            f"--bDNA/--bRNA it takes {DEFAULT_BULGES} DNA + {DEFAULT_BULGES} RNA bulge, the "
            "default budget)" if (bdna, brna) == (DEFAULT_BULGES, DEFAULT_BULGES) else
            f"assembly-search --bDNA {bdna} --bRNA {brna}, which searches each haplotype "
            f"on an index of its own"
        )
        for index_dir, why in in_the_way:
            error(
                f"--genome {genomedir} is the {hap['haplotype']} haplotype of the personal "
                f"assembly {hap['individual']}, and {index_dir} {why}. Search the individual "
                f"with {assembly_search}. Or, when no search is using {index_dir}, remove it "
                f"and {rerun}{note}: it then builds the index from {genomedir}."
            )
    for index_dir, held in foreign_index_sources(cwd, genomedir):
        error(
            f"{index_dir} holds the genome in {held}, not {genomedir}: the two folders "
            f"have the same name, and a search takes an index by that name alone, so this "
            f"one would search {held}. If {held} is this same folder under another path, "
            f"is no longer needed, or gets another name, remove {index_dir} when no search "
            f"is using it; otherwise give this folder another name. Then {rerun}{note}: it "
            f"builds the index of its name from this folder."
        )
    if not outside or index_path != "_":
        return False
    try:
        clear_stale_haplotype_indexes(cwd, genomedir)
    except OSError as e:
        error(
            f"An index of {name} under genome_library/ was built before the FASTA files "
            f"of {genomedir} changed, and could not be removed ({e}). Remove it and "
            f"{rerun}{note}."
        )
    return True


def _record_built_index_source(outputfolder: str, genomedir: str, index_name: str) -> None:
    """After a pipeline that ended on its own: if it built the reference index
    itself (its log_verbose.txt has _BUILT_REFERENCE_INDEX_LINE), records in the
    index the genome folder it was built from (assembly_reconcile.stamp_index_source),
    which _check_genome_name_is_its_own reads. Only the run that built an index
    records it: of two runs that started together, of two folders of the same name,
    one built the index and the other searched it."""
    try:
        with open(os.path.join(outputfolder, "log_verbose.txt")) as log_verbose:
            built = any(line.rstrip("\n") == _BUILT_REFERENCE_INDEX_LINE for line in log_verbose)
    except OSError:
        return
    if built:
        stamp_index_source(
            current_working_directory, genomedir,
            os.path.join(current_working_directory, "genome_library", index_name),
        )


def _per_sample_post_analysis_note() -> str:
    """What the per-sample banner says of its post-analysis (2.10.0), as the switches set it:
    the haplotype pre-check (--no-haplotype-precheck sets CRISPRME_HAPLOTYPE_PRECHECK=0 before
    the banner) and the pieces (CRISPRME_POSTPROC_PIECES=0), read as the post-analysis reads
    them (haplotype_precheck.switch_on: 0, false, no or off, in any case)."""
    import haplotype_precheck as _hpc  # PostProcess is on sys.path (script_path)
    precheck = _hpc.switch_on(os.environ, "CRISPRME_HAPLOTYPE_PRECHECK")
    pieces = _hpc.switch_on(os.environ, "CRISPRME_POSTPROC_PIECES")
    return (
        "Its post-analysis "
        + ("skips the raw targets no sample can have (the haplotype pre-check)" if precheck
           else "expands every raw target (the haplotype pre-check is off: "
                "--no-haplotype-precheck or CRISPRME_HAPLOTYPE_PRECHECK=0)")
        + (" and runs in pieces over the --thread workers" if pieces
           else " and runs one process a chromosome (CRISPRME_POSTPROC_PIECES=0)")
        + "; pass --population-level for each window's worst case instead."
    )


def complete_search() -> None:
    args = input_args[2:]  # retrieve complete-search input arguments
    if "--help" in args or not args:  # print help
        _show_help(print_help_complete_search, "--help" in args)
    # AFTER the help, not before it. Reading the help uses no memory, and warning about
    # RAM there put a WARNING on the stderr of a command that is only answering a
    # question -- on a 15.6 GB CI runner, every time.
    warn_low_memory()  # non-fatal low-memory warning (Docker Desktop, etc.)
    _check_unknown_flags(args)  # fail on a typo'd flag before doing any work
    check_crisprme_dirtree()  # check crisprme directory tree structure
    _check_mandatory_args(args)  # check mandatory arguments
    genomedir = _check_genome(args, current_working_directory)  # input genome folder
    variant = "--vcf" in args  # variant-aware search?
    vcfdir = _check_vcf(args, variant)  # input variants dataset
    guidefile = _check_guide(args, "--guide" in args)  # guide file
    sequence_file = _check_sequence(args, "--sequence" in args)  # sequence
    sequence_use = bool(sequence_file)  # use sequence file for guide
    assert sum([bool(guidefile), bool(sequence_file)]) == 1
    pamfile = _check_pam(args)  # pam file
    _check_pam_file(pamfile)  # its name and its one motif line, read below
    index_path = _check_index_path(args)  # prebuilt reference-index library, or "_"
    # VCF FILTER values to treat as passing (default: "PASS,." per VCF spec §1.6.1)
    vcf_filter_pass_values = _check_vcf_filter_pass_values(args)
    base_start, base_end = _check_be_window(args, "--be-window" in args)  # base editing window
    base_set = _check_be_base(args, "--be-base" in args)  # base editing bases
    annotationfile = _check_annotation(args, "--annotation" in args)  # annotation file
    annotationfile = _check_personal_annotation(args, annotationfile, "--personal_annotation" in args) # personal annotation file
    samplefile = _check_samples_ids(args, variant)  # samples ids file
    gene_annotation = _check_gene_annotation(args, "--gene_annotation" in args)  # gene annotation file
    mm = _check_mm(args)  # mismatches
    _bdna_given, _brna_given = "--bDNA" in args, "--bRNA" in args
    bDNA, bRNA = _check_bdna(args, _bdna_given), _check_brna(args, _brna_given)  # bulges
    bMax = max(bDNA, bRNA)  # maximum number of bulges
    merge_t = _check_merge(args, "--merge" in args)  # merge threshold
    sorting_criteria_scoring = _check_sorting_criteria_scoring(args, "--sorting-criteria-scoring" in args)  # sorting criteria score columns
    sorting_criteria = _check_sorting_criteria(args, "--sorting-criteria" in args)  # sorting criteria (mm+bulges) columns
    sites_only_guard = _check_sites_only_guard(args)  # the sites-only density guard's bits
    _refuse_no_temp_folder()  # (before the output folder is made)
    outputfolder = _check_output(args)  # output folder
    # (given no --samplesID, the samples lists of its datasets: their listing goes in the
    # output folder only once the pre-flight has passed, as a refusal leaves it empty)
    samples_taken = (_samples_list_for_search(vcfdir)
                     if variant and "--samplesID" not in args else [])
    thread = _check_threads(args, "--thread" in args)  # number of threads
    full_input_validate = "--full_input_validate" in args

    # Two analysis modes. POPULATION-LEVEL: the SNP variant post-analysis emits ONE
    # worst-POSSIBLE representative off-target per IUPAC window instead of enumerating the
    # 2^k haplotype lattice / the observed per-sample haplotypes -- the enumeration-free path
    # that stays tractable on dense/aggregate panels (the per-sample enumeration was measured
    # 49h+ without completing on a 4x-density panel; see docs/DESIGN_2.5.1_two_pass_fast_mode.md).
    # Rows are worst-possible / PUTATIVE with an EXACT worst-case CFD and dataset-level allele
    # frequencies. PER-SAMPLE: resolves genotypes into observed haplotypes (CONFIRMED cis +
    # named carriers + exact joint AF) -- what a genotyped+phased panel is built for.
    # The DEFAULT is context-aware (2.8.0, resolved just below): per-sample on a phased
    # genotyped index, population-level otherwise; --per-sample / --population-level override.
    # Propagated to the whole post-analysis subprocess tree via the internal env var
    # CRISPRME_FAST_MODE (submit_job -> pools -> post_analisi_*.sh -> new_simple_analysis.py all
    # inherit os.environ): "1" = population-level, "0" = per-sample. We ALWAYS set it so the
    # resolved mode propagates. (The env var keeps its internal name to avoid resweeping the
    # shell chain; it is not user-facing. The pre-2.5.4 --fast/--full flags are gone.)
    # Context-aware DEFAULT (2.8.0): on a genotyped + PHASED index the per-sample
    # resolution (CONFIRMED cis + named carriers + exact joint AF) is what the panel is
    # built for, so it is the DEFAULT; population-level otherwise (sites-only / unphased /
    # hybrid / reference / unknown -- where per-sample buys little or nothing and the
    # worst-case screen is the right call). Explicit flags always win and are mutually
    # exclusive: --per-sample forces genotype resolution, --population-level forces the
    # worst-case screen (a resolution choice: which mode is faster depends on the panel,
    # METHODS.md section 5). (data_type is read from the Phase-2.1 registry manifest.)
    _force_ps = "--per-sample" in args
    _force_pop = "--population-level" in args
    if _force_ps and _force_pop:
        error("--per-sample and --population-level are mutually exclusive; omit both to "
              "auto-select by index type (per-sample on a phased genotyped index).")
    # The datasets the search names whose registry says sites-only: no genotypes to resolve,
    # so their post-analysis is population-level whatever the mode (new_simple_analysis.py).
    # --per-sample on such datasets alone is then the population-level analysis, as said.
    _named = [os.path.basename(os.path.normpath(_v)) for _v in (
        resolve_vcf_dataset_dirs(vcfdir, current_working_directory) if variant else [])]
    _sites_only = [
        _n for _n in dict.fromkeys(_named)
        if _registry_data_type(os.path.join(current_working_directory, "Dictionaries",
                                            f"registry_{_n}")) == "sites-only"
    ]
    # A per-sample analysis resolves each sample's genotypes, read from the dataset's
    # genotype store (Dictionaries/genotypes_<vcf>/) or its classic per-sample dictionaries.
    # An install with neither -- download --what index --no-genotypes, or a genotype tar that
    # did not come -- has the registry alone: a per-sample analysis there joins no two SNPs of
    # a site and drops what only such a pair reaches, while the population-level one reports
    # each site's worst case. So it runs population-level, and says why. A sites-only dataset
    # has no store to install and is not one of these: its own post-analysis is the
    # population-level one whatever the mode (above), so it leaves the mode of the datasets
    # beside it as it is.
    _no_store = [_vn for _vn in (_datasets_without_genotypes(vcfdir) if variant else [])
                 if _vn not in _sites_only]
    if _force_ps and _sites_only and set(_sites_only) == set(_named):
        print(
            f"WARNING [complete-search]: --per-sample has nothing to resolve here, as what "
            f"it searches is sites-only, with no genotypes ({', '.join(_sites_only)}): the "
            f"population-level analysis runs instead.",
            flush=True,
        )
        per_sample = False
    elif _force_ps:
        per_sample = True
    elif _force_pop:
        per_sample = False
    else:
        _dt = _registry_data_type_for_search(args)
        per_sample = _dt == "genotyped-phased"
    if per_sample and _no_store:
        per_sample = False
        # Such a run's indel rows still name carriers: the indel logs (Dictionaries/
        # log_indels_<vcf>/) come with the index, and a row whose site needs a SNP too lists
        # every carrier of the indel, as no genotype says which of them has the SNP
        # (analisi_indels_NNN.py).
        print(
            f"WARNING [complete-search]: no genotype store (Dictionaries/genotypes_<vcf>/) "
            f"and no per-sample dictionaries for {', '.join(_no_store)}: running the "
            f"POPULATION-LEVEL analysis{' instead of --per-sample' if _force_ps else ''}, "
            f"which reports each site's worst case: a row of "
            f"{'its' if len(_no_store) == 1 else 'their'} SNPs names no carrier, and a row "
            f"with an indel lists the indel's carriers; a per-sample one would lose the "
            f"off-targets that need two SNPs of a sample together. To get carriers "
            f"and CONFIRMED cis phasing, install the store: crisprme.py download --what "
            f"index --index-name <the index> (without --no-genotypes).",
            flush=True,
        )
    elif per_sample and not _force_ps:
        print(
            "[complete-search] genotyped + PHASED index detected -> PER-SAMPLE analysis "
            "by DEFAULT: CONFIRMED cis phasing + named carrier samples + exact joint "
            "allele frequency. Pass --population-level for each window's worst case "
            "instead (a resolution choice: which mode is faster depends on the panel, "
            "METHODS.md section 5).",
            flush=True,
        )
    # The pre-2.5.4 --fast / --full flags were removed (no aliases). argparse-free parsing
    # here means an unknown flag is silently ignored, so a saved stock/2.5.3 script passing
    # --full would quietly run with NO explicit mode and no error. Warn loudly and point at
    # the replacements so the no-op is not invisible.
    for _retired in ("--full", "--fast"):
        if _retired in args:
            print(
                f"WARNING [complete-search]: '{_retired}' was removed in 2.5.4 and is IGNORED. "
                f"The analysis mode now auto-selects by index (per-sample on a phased genotyped "
                f"index, population-level otherwise); force it with --per-sample / "
                f"--population-level. '{_retired}' used to select the "
                f"{'per-sample' if _retired == '--full' else 'population-level'} analysis.",
                flush=True,
            )
    os.environ["CRISPRME_FAST_MODE"] = "0" if per_sample else "1"
    population_level = not per_sample
    if per_sample and _sites_only:
        print(
            f"[complete-search] Sites-only, with no genotypes to resolve: "
            f"{', '.join(_sites_only)}. A sites-only dataset's rows are the population-level "
            f"analysis's (worst-possible off-targets with no carriers), beside the per-sample "
            f"rows of the other dataset(s).",
            flush=True,
        )

    # The carrier gate (haplotype_prioritizer.py, which the search runs on its integrated
    # results before the report): a population-level row of a genotyped dataset is checked
    # against the dataset's phased genotypes by default, a sites-only dataset's rows against
    # the phased HGDP + 1000 Genomes genotypes on request (--prioritize-observed), and the
    # report ranks a combination no haplotype carries after every other row. It changes no
    # row. Passed to the pipeline through the environment, as the mode is.
    if "--prioritize-observed" in args and "--no-prioritize-observed" in args:
        error("--prioritize-observed and --no-prioritize-observed are mutually exclusive")
    gate_setting = ("on" if "--prioritize-observed" in args
                    else "off" if "--no-prioritize-observed" in args else "auto")
    os.environ["CRISPRME_PRIORITIZE_OBSERVED"] = gate_setting
    os.environ["CRISPRME_GATE_MIN_EXPECTED"] = f"{_check_gate_min_expected(args):g}"
    if variant:
        import haplotype_prioritizer as _hp

        _gate_status, _gate_panels = _hp.plan_panels(
            os.path.join(current_working_directory, "Dictionaries"),
            list(dict.fromkeys(_named)), "per-sample" if per_sample else "population-level",
            gate_setting, os.environ.get("CRISPRME_GENOTYPE_TIER") or None)
        _bound, _unlisted = _hp.gate_scope(
            os.path.join(current_working_directory, "Dictionaries"),
            list(dict.fromkeys(_named)), "per-sample" if per_sample else "population-level",
            gate_setting)
        _bound_text = (
            "; a combination of a sites-only dataset that no panel can check, whose "
            "variants' frequencies fail the bound (product >= 1e-06, rarest >= 0.001), "
            "is ranked after the others too" if _bound else "")
        _scope = (" (of the rows that name no carrier: the sites-only dataset's)"
                  if _unlisted else "")
        if _gate_status == "run":
            print(
                f"[complete-search] Carrier gate: each row's variant combination{_scope} "
                f"is checked against the phased genotypes of "
                f"{', '.join(_n for _n, _r, _role in _gate_panels)}; the report ranks a "
                f"combination no haplotype carries after every other row (a table of its own "
                f"after the top-1000){_bound_text}, and drops none. --no-prioritize-observed "
                f"turns it off.",
                flush=True,
            )
        elif _gate_status == "bound":
            print(
                f"[complete-search] Carrier gate: no phased panel to check the sites-only "
                f"rows against (--prioritize-observed reads the phased {_hp.ORACLE_PANEL} "
                f"genotypes, which crisprme.py download --what genotype-oracle installs): "
                f"their combinations of two or more variants are checked against the "
                f"frequency bound (product of the variants' frequencies >= 1e-06, rarest >= "
                f"0.001), and the report ranks one below it after every other row, in a table "
                f"of its own after the top-1000; it drops none. --no-prioritize-observed "
                f"turns it off.",
                flush=True,
            )
        elif _gate_status == "untiered":
            print(
                "[complete-search] Carrier gate: not run, as the genotyped datasets of this "
                "search have the classic per-sample dictionaries alone, not the phased "
                "genotype store the gate reads (Dictionaries/genotypes_<vcf>/, which "
                "build-index-only --samplesID writes and a downloaded index has): the rows "
                "are reported unchecked.",
                flush=True,
            )
        if _hp.oracle_missing(os.path.join(current_working_directory, "Dictionaries"),
                              list(dict.fromkeys(_named)), gate_setting,
                              os.environ.get("CRISPRME_GENOTYPE_TIER") or None):
            print(
                f"WARNING [complete-search]: --prioritize-observed: the phased "
                f"{_hp.ORACLE_PANEL} genotypes the sites-only rows are checked against are "
                f"not installed (Dictionaries/genotypes_{_hp.ORACLE_PANEL}/, or the folder "
                f"CRISPRME_GENOTYPE_TIER names), so they are checked against "
                + (f"the phased genotypes of "
                   f"{', '.join(_n for _n, _r, _role in _gate_panels)} and the frequency bound"
                   if _gate_panels else "the frequency bound alone")
                + ". Install them with: crisprme.py download --what genotype-oracle",
                flush=True,
            )

    # ALTERNATIVE-ALIGNMENT output (the altMerge / *_all_results_with_alternative_alignments.tsv
    # dump = the NON-best alignments per locus cluster). It grows combinatorially with the edit
    # budget and its post-analysis (sort + resultIntegrator on the altMerge file) is the single
    # most expensive step on a large search -- yet nothing in the report reads it (the report,
    # summary tables, mm+b matrix and top-100 panel are all built from bestMerge ->
    # integrated_results). Its only real consumer is assembly-search's haplotype reconciliation.
    # So it is EMITTED BY MODE: OFF for a population-level analysis, ON for a per-sample one
    # (where the observed-haplotype detail is wanted and bounded). --alt-alignments /
    # --no-alt-alignments override explicitly. The default is purely MODE-driven here (a
    # search of sites-only panels alone is population-level even under --per-sample, so it
    # stays alt-off). Propagated to the post-analysis subprocess tree via the
    # internal env var CRISPRME_EMIT_ALT_ALIGNMENTS ("1"=emit, "0"=skip), mirroring
    # CRISPRME_FAST_MODE. (assembly-search reconciles from integrated_results.tsv only since
    # PR #49, so it no longer force-passes --alt-alignments; its per-haplotype searches run lean.)
    if "--alt-alignments" in args and "--no-alt-alignments" in args:
        error("--alt-alignments and --no-alt-alignments are mutually exclusive")
    if "--no-alt-alignments" in args:
        emit_alt = False
    elif "--alt-alignments" in args:
        emit_alt = True
    else:
        emit_alt = per_sample  # default: ON under --per-sample, OFF for population-level
    os.environ["CRISPRME_EMIT_ALT_ALIGNMENTS"] = "1" if emit_alt else "0"

    # Intermediate-output cleanup: by default the pipeline removes the bulky
    # pre-integration working files (the merged bestMerge/altMerge tables, the raw
    # all_results_with_alternative_alignments.tsv, and the per-chromosome population
    # summaries -- tens of GB on a genome-wide run) once the finalized
    # integrated_results + report are produced. --keep-intermediates retains them.
    # The canonical outputs (integrated_results.tsv/.zip, the report.zip, the
    # alt-alignments .zip, the co-occurrence/HVDR sidecars, and the web .db index)
    # are kept either way. Threaded to submit_job via os.environ (inherited).
    os.environ["CRISPRME_KEEP_INTERMEDIATES"] = (
        "True" if "--keep-intermediates" in args else "False"
    )

    # Shareable report bundle: slim by default (human-facing layer only). --report-full
    # makes the auto-generated end-of-search report ALSO bundle the heavy redundant data
    # (complete integrated_results.gz, raw SNP+SNP co-occurrence, variant_created tier,
    # high-variant-density BED). Threaded to submit_job via CRISPRME_REPORT_FULL, which the
    # shell turns into `generate_report.py --report-full`; the web "full report" checkbox
    # sets the same env var. Mirrors the standalone `generate-report --report-full`.
    os.environ["CRISPRME_REPORT_FULL"] = (
        "True" if "--report-full" in args else "False"
    )

    # ML off-target scorer for the SECOND score column beside CFD (CFD stays the primary
    # score). This is ALWAYS CRISPR-Bulge -- the accurate, MIT-licensed model that was
    # trained on bulge-containing off-targets and runs in the dedicated cbulge conda env
    # via the scorer-runner.
    # CRISPRME_SCORER_SELECT is retained as the internal signal (report/web read it from
    # .Params.txt to label the column) but is no longer user-selectable. --compute-backend
    # selects the scorer device (GPU optional; ALWAYS a graceful CPU fallback):
    #   cpu (default) | gpu/auto (auto-pick cuda->metal->cpu) | cuda (NVIDIA/Linux) |
    #   metal (Apple Silicon). A requested accelerator that is absent -- or that
    #   miscomputes the model, e.g. tensorflow-metal's GRU -- degrades to CPU with a
    #   warning (see compute_backend.py + crispr_bulge_score.load_models). Both thread
    #   through the post-analysis subprocess tree (submit_job -> pools ->
    #   new_simple_analysis/analisi_indels) as env vars, exactly like CRISPRME_FAST_MODE.
    scorer = "crispr-bulge"
    os.environ["CRISPRME_SCORER_SELECT"] = scorer

    compute_backend = "cpu"
    if "--compute-backend" in args:
        try:
            compute_backend = args[args.index("--compute-backend") + 1].lower()
        except IndexError:
            error("--compute-backend requires a value: cpu | gpu | auto | cuda | metal")
        if compute_backend not in ("cpu", "gpu", "auto", "cuda", "metal"):
            error("--compute-backend must be one of: cpu | gpu | auto | cuda | metal")
    os.environ["CRISPRME_COMPUTE_BACKEND"] = compute_backend

    # The CRISPR-Bulge ML scorer produces the SECOND score column beside CFD and is a
    # first-class part of the pipeline -- we own its conda env. A missing/broken scorer
    # env must NOT silently degrade a search to CFD-only: check it HERE, before the
    # (long) search starts, and FAIL FAST with the one command that fixes it, instead of
    # discovering it per-chromosome in post-analysis after hours of searching. A user who
    # deliberately wants CFD-only on a box where the env can't be built opts in explicitly
    # with CRISPRME_SKIP_SCORER_ENV=1 (the same switch the installer honors) -- then the
    # run proceeds CFD-only with a single loud notice.
    _scorer_optout = os.environ.get("CRISPRME_SKIP_SCORER_ENV", "0") == "1"
    _scorer_name, _scorer_ready, _scorer_issues = "crispr-bulge", False, "unknown reason"
    try:
        sys.path.insert(0, corrected_origin_path)
        import scorer_env as _se
        _scorer_name = _se.DEFAULT_ENV   # honors CRISPRME_SCORER_ENV; the runtime scorer uses the same
        _hc = _se.health_check(_scorer_name)
        _scorer_ready = _hc.get("status") == _se.OK
        _scorer_issues = "; ".join(m for _, m in _hc.get("issues", [])) or "unknown reason"
    except Exception as _e:   # scorer_env itself unimportable -> treat as not-ready
        _scorer_ready, _scorer_issues = False, f"scorer_env unavailable: {_e}"

    if not _scorer_ready:
        if _scorer_optout:
            # Deliberate CFD-only run. ONE loud notice on stdout -- never stderr, which the
            # post-analysis pipeline treats as fatal. The CRISPR-Bulge column will be -1.
            print(
                f"NOTICE [complete-search]: CRISPRME_SKIP_SCORER_ENV=1 -> running CFD-only; the "
                f"'{_scorer_name}' CRISPR-Bulge ML scorer is disabled and its score column will be -1. "
                f"(reason: {_scorer_issues})",
                flush=True,
            )
        else:
            error(
                f"the '{_scorer_name}' CRISPR-Bulge scorer env is not ready (reason: {_scorer_issues}). "
                f"CRISPRme+ scores every off-target with CFD AND CRISPR-Bulge, so starting the search "
                f"now would silently drop the ML score column. Fix it with:  crisprme.py scorer-env "
                f"create  (diagnose with 'crisprme.py scorer-env doctor'; the official Docker image "
                f"ships it pre-built). To intentionally run CFD-only anyway, set CRISPRME_SKIP_SCORER_ENV=1."
            )

    # --prune-pam: filter a PAM-less index (e.g. an all-N "NNN" index), or a dedicated
    # one of a PAM that holds the motif given with --pam (NRR for NGG), down to that motif,
    # applied at CRISPRitz leaf-emit as a skip-before-write (one index serves many PAMs).
    # It only *narrows* output -- it never changes a dedicated-index result. A dedicated
    # index for --pam, when installed, is still the one searched, and pruning it is a
    # no-op. Needs a CRISPRitz build that supports --prune-pam. Against the stored flank
    # width K, a PAM of length L > K is refused, a shorter 3' PAM is N-padded to K, and a
    # shorter 5' PAM off a wider flank is refused. A search prunes by itself when only
    # such an index serves it (_prune_on_its_own, below), so the flag is needed only to
    # prune where an index serves unpruned too (an all-N one of the PAM's width).
    # (Before 2.10.0 it needed --index-path, and a search did not prune by itself.)
    prune_pam = "--prune-pam" in args

    # cap on TOTAL edits per alignment (--max-total-edits, issue #107): prevents
    # combined-edit alignments (e.g. 6mm+2+2 bulges = 10) from bloating the
    # intermediate files, scoring and post-analysis. Enforced INSIDE the TST
    # search (pruned before generation, --max-edits) with a post-search awk drop
    # as a backstop for the -r/brute-force path. Default 6, sized for the recommended
    # default search (4 mismatches + 1 DNA + 1 RNA bulge = 6) so a bulged off-target at the
    # full mismatch budget is NOT silently pruned; it stays lowerable as a perf backstop.
    # Must be a non-negative integer (validated below); set it to mm+bDNA+bRNA to keep every
    # requested-depth alignment. (A real off-target rarely stacks many mismatches AND several bulges.)
    max_total_edits = 6
    if "--max-total-edits" in args:
        try:
            max_total_edits = int(args[args.index("--max-total-edits") + 1])
        except (IndexError, ValueError):
            error("Please provide a non-negative integer for --max-total-edits")
        if max_total_edits < 0:
            error("--max-total-edits must be a non-negative integer")
    # the most ambiguous columns a reported SNP variant row may rest on unless its carriers
    # hold its variants together on one phased haplotype (--max-degeneracy; -1, the
    # default, is no cap). new_simple_analysis.py reads it from
    # CRISPRME_MAX_DEGENERACY, inherited by the post-analysis like CRISPRME_FAST_MODE.
    max_degeneracy = -1
    if "--max-degeneracy" in args:
        try:
            max_degeneracy = int(args[args.index("--max-degeneracy") + 1])
        except (IndexError, ValueError):
            error("Please provide a non-negative integer for --max-degeneracy")
        if max_degeneracy < 0:
            error("--max-degeneracy must be a non-negative integer")
        if not variant:
            print(
                "WARNING [complete-search]: --max-degeneracy caps the ambiguous columns of "
                "variant rows, and this search has no --vcf: it changes nothing.",
                flush=True,
            )
    os.environ["CRISPRME_MAX_DEGENERACY"] = str(max_degeneracy)
    # 2.10.0: the exact haplotype pre-check of a per-sample search, and its carriers-first
    # twin on the indel side (new_simple_analysis.py, analisi_indels_NNN.py), are on unless
    # --no-haplotype-precheck turns them off (as CRISPRME_HAPLOTYPE_PRECHECK=0 in the
    # environment does); inherited by the post-analysis like CRISPRME_FAST_MODE
    if "--no-haplotype-precheck" in args:
        os.environ["CRISPRME_HAPLOTYPE_PRECHECK"] = "0"

    # the sites-only density guard's bits (_check_sites_only_guard, read before the output
    # folder is made), for the post-analysis: CRISPRME_SITES_ONLY_GUARD, -1 is off
    os.environ["CRISPRME_SITES_ONLY_GUARD"] = str(sites_only_guard)

    # extract pam seq from file
    pam_len = 0
    total_pam_len = 0
    with open(pamfile, "r") as pam_file:
        # its one motif line (_check_pam_file refused a file holding more: only the
        # first line is used, so a second motif would be silently ignored)
        pam_char = pam_file.readline()
        total_pam_len = len(pam_char.split(" ")[0])
        index_pam_value = pam_char.split(" ")[-1]
        if int(pam_char.split(" ")[-1]) < 0:
            end_idx = int(pam_char.split(" ")[-1]) * (-1)
            pam_char = pam_char.split(" ")[0][0:end_idx]
            pam_len = end_idx
            pam_begin = True
        else:
            end_idx = int(pam_char.split(" ")[-1])
            pam_char = pam_char.split(" ")[0][end_idx * (-1) :]
            pam_len = end_idx
            pam_begin = False

    # Issue #105 (odd-length partially-degenerate PAM + bulges crashing the CRISPRitz
    # C++ engine with a heap-corruption abort) was fixed in CRISPRitz, and CRISPRme+
    # hard-pins a later CRISPRitz on every install surface (Docker and
    # install_from_source.sh build the tag in crispritz_ref / CRISPRITZ_REF, and the
    # Bioconda recipe bounds its crispritz pin to it: docs/RELEASING.md). The pin moves with
    # each release, so this names none.
    # No supported install can therefore run a vulnerable engine, so the old runtime
    # warning here was removed: it fired on the DEFAULT PAM (then NRG, now NRR: odd-length,
    # with the partially-degenerate "R"), crying wolf on essentially every default
    # search about a crash that cannot occur on the shipped stack.

    genome_ref = os.path.basename(genomedir)
    annotation_name = os.path.basename(annotationfile)
    # The nuclease name is parsed from the PAM filename, which follows the
    # <length>-<motif>-<CasName>.txt convention (e.g. 20bp-NGG-SpCas9.txt):
    # _check_pam_file refused any other name before anything was done.
    nuclease = _nuclease_of(pamfile)
    # Treat --max-total-edits as the single "max edits" knob (mirroring the web slider):
    # when the user did NOT specify per-type bulges, default to ONE DNA + ONE RNA bulge
    # (bounded by the bulge depth a search can REACH here). We deliberately cap the derived
    # default at a SINGLE bulge of each type: that is the recommended default search (4mm +
    # 1 DNA + 1 RNA) and stays in the CRISPR-Bulge scorer's validated single-bulge domain
    # (>=2-bulge sites are out of domain -- see the report scores legend). A deeper search
    # is opt-in via explicit --bDNA/--bRNA (which always win). The reference term of the cap
    # is buildable-aware (the reference index is built on demand from the shipped raw genome,
    # as the search shell does), so a fresh/dict-less install still gets its 1 bulge; the
    # variant term stays strictly installed-index-based. If no index can supply bulges and no
    # raw genome exists the search stays bulge-free (fast, safe).
    _SIMPLE_BULGE_CAP = DEFAULT_BULGES
    _no_bulges_reached = False
    if not _bdna_given and not _brna_given and max_total_edits > 0:
        # (an index that serves only pruned counts: the search then prunes by itself)
        _idx_cap = _installed_index_bulge_cap(pam_char, genome_ref, variant,
                                              prune=_engine_prunes(), three_prime=not pam_begin,
                                              guide_len=total_pam_len - pam_len,
                                              index_path=index_path, genomedir=genomedir)
        _derived = min(max_total_edits, _idx_cap, _SIMPLE_BULGE_CAP)
        if _derived > 0:
            bDNA = bRNA = _derived
            bMax = max(bDNA, bRNA)
            print(
                f"[complete-search] no --bDNA/--bRNA given: defaulting to {_derived} "
                f"bulge(s) of each type (single-bulge domain; reachable index bulge depth "
                f"{_idx_cap}). Pass explicit --bDNA/--bRNA for a deeper search."
            )
        else:
            _no_bulges_reached = True
    # The search prunes by itself, as if --prune-pam was given, when only an index that
    # needs it serves it (_prune_on_its_own; the search script decides the same, for a web
    # search too): said here first, and recorded in the run's Params.txt.
    prune_auto = None
    wide_budget_note = None  # _warn_wide_bulge_budget's, for .Params.txt
    if not prune_pam:
        prune_auto = _prune_on_its_own(
            index_path, genome_ref,
            resolve_vcf_dataset_dirs(vcfdir, current_working_directory) if variant else [],
            pam_char, max(bDNA, bRNA) + 1, not pam_begin, total_pam_len - pam_len, bDNA, bRNA)
    if prune_auto:
        prune_pam = True
        print(_prune_note(prune_auto, pam_char), flush=True)
    if variant:
        _refuse_no_variant_index(
            resolve_vcf_dataset_dirs(vcfdir, current_working_directory), genome_ref, pam_char,
            bDNA, bRNA, prune_pam, not pam_begin, total_pam_len - pam_len, index_path)
        # (an index of one build of a dataset beside the Dictionaries of another, as a data
        # folder upgraded from CRISPRme 2.8.1 can hold, or an enrichment in place of another
        # build that the search reads: refused before anything is written)
        _refuse_mixed_builds(
            resolve_vcf_dataset_dirs(vcfdir, current_working_directory), genome_ref, pam_char,
            bDNA, bRNA, prune_pam, not pam_begin, total_pam_len - pam_len, index_path,
            genome_dir=genomedir)
        wide_budget_note = _warn_wide_bulge_budget(
            resolve_vcf_dataset_dirs(vcfdir, current_working_directory), genome_ref,
            index_path, mm, bDNA, bRNA, max_total_edits)
    if variant and index_path != "_" and (bDNA or bRNA):
        _refuse_no_reference_index(index_path, genome_ref, pam_char, max(bDNA, bRNA) + 1,
                                   prune_pam, not pam_begin, total_pam_len - pam_len, bDNA, bRNA,
                                   resolve_vcf_dataset_dirs(vcfdir, current_working_directory))
    if _no_bulges_reached:
        # A 0-bulge search reports a site that needs a bulge at its next best alignment, or
        # not at all, and the rest of the run reads as any other: never silently. Under
        # --index-path a search builds no reference index (its library alone serves one).
        if index_path != "_":
            advice = (f"Install an index of it in that library (crisprme.py download --what "
                      f"index, or crisprme.py build-index-only), or run without --index-path, "
                      f"where a search with --bDNA/--bRNA takes an index of the working "
                      f"directory's library, or builds one from the genome")
        else:
            advice = "Pass --bDNA/--bRNA explicitly (a search builds an index it can build)"
        print(
            f"WARNING [complete-search]: no --bDNA/--bRNA given, and no index this search can "
            f"use holds bulges for PAM {pam_char} on {genome_ref}"
            + (f" in --index-path {index_path}" if index_path != "_" else "")
            + f": searching with NO bulges, so bulged off-targets are not reported. {advice}.",
            flush=True,
        )
    # [max-total-edits] Surface the silent combined-edit prune (issue #107): when the
    # requested mm + bulges exceed the cap, any alignment stacking more than
    # max_total_edits edits is PRUNED inside the TST search -- the exact reason a deep
    # off-target (e.g. chr14:63727708 = 5mm + 2 bulges = 7 edits) is missed on a default
    # run. Keep the conservative default (advanced users raise it), but never silent.
    if 0 <= max_total_edits < mm + bDNA + bRNA:
        print(
            f"WARNING [complete-search]: --max-total-edits {max_total_edits} is below the "
            f"requested {mm}mm + {bDNA} DNA + {bRNA} RNA bulges = {mm + bDNA + bRNA} total "
            f"edits. Alignments needing more than {max_total_edits} COMBINED edits are "
            f"PRUNED (e.g. a 5mm+2-bulge = 7-edit off-target is dropped). Raise "
            f"--max-total-edits to {mm + bDNA + bRNA} to keep such deep off-targets.",
            flush=True,
        )
    # [indel window] A target that holds an indel is searched in its fake-indel window, so
    # one longer than the window holds (guide, PAM and DNA bulges counted) is in no index:
    # said here for each variant dataset whose windows are too short for this search
    # (_indel_window_notes), and into the run's Params.txt
    window_notes = (_indel_window_notes(resolve_vcf_dataset_dirs(vcfdir, current_working_directory),
                                        total_pam_len, bDNA, genome_ref, index_path)
                    if variant else [])
    for _note in window_notes:
        print(_note, flush=True)
    if bMax != 0:
        search_index = True
    else:
        search_index = False
    # A search with bulges, or a variant-aware one, takes the genome's index and its
    # variant genomes by the genome folder's name alone: refuse one whose folder
    # shares its name with another genome folder (_check_genome_name_is_its_own).
    record_index_source = (search_index or variant) and _check_genome_name_is_its_own(
        genomedir, index_path, bMax, pam_char, prune_pam, not pam_begin, bDNA, bRNA,
        total_pam_len - pam_len
    )
    # A search that reads an all-N index whose flank is wider than its PAM says so, and what
    # that costs (_wider_flank_notes): on stdout, and into the run's Params.txt
    prune_notes = []
    if prune_pam:
        _three = not pam_begin
        _guide = total_pam_len - pam_len
        # (the reference index from --index-path, or else from the working directory's
        # library, as the search script takes it)
        _ref_lib = (index_path if index_path != "_"
                    else os.path.join(current_working_directory, "genome_library"))
        _taken = [_index_the_search_takes([_ref_lib], pam_char, genome_ref, bMax + 1, True,
                                          _three, _guide, bDNA, bRNA, False)] if bMax else []
        if variant:
            for _vdir in resolve_vcf_dataset_dirs(vcfdir, current_working_directory):
                _taken.append(_index_the_search_takes(
                    _variant_libraries(index_path), pam_char,
                    f"{genome_ref}+{os.path.basename(os.path.normpath(_vdir))}", bMax + 1, True,
                    _three, _guide, bDNA, bRNA, True))
        prune_notes = _wider_flank_notes([t for t in _taken if t], pam_char, genomedir)
        for _note in prune_notes:
            print(_note, flush=True)
    if variant:
        genome_idx_list = []
        with open(vcfdir, "r") as vcfs:
            for line in vcfs:
                if line.strip():
                    if line[-2] == "/":
                        line = line[:-2]
                    base_vcf = os.path.basename(line)
                    genome_idx_list.append(
                        pam_char
                        + "_"
                        + str(bMax + 1)  # for alignments starting with gaps
                        + "_"
                        + genome_ref
                        + "+"
                        + base_vcf.strip()
                    )
        genome_idx = ",".join(genome_idx_list)
        ref_comparison = True
    else:
        genome_idx = pam_char + "_" + str(bMax + 1) + "_" + genome_ref
        ref_comparison = False
    # os.chdir(script_path)
    # write crisprme version to file
    with open(outputfolder + "/.command_line.txt", "w") as p:
        p.write("input_command\t" + " ".join(sys.argv[:]))
        p.write("\n")
        p.close()
    with open(outputfolder + "/.version.txt", "w") as p:
        p.write("crisprme_version\t" + __version__)
        p.write("\n")
        p.close()
    # write parameters to file
    with open(outputfolder + "/Params.txt", "w") as p:
        p.write("Genome_selected\t" + genome_ref.replace(" ", "_") + "\n")
        p.write("Genome_ref\t" + genome_ref + "\n")
        if search_index:
            p.write("Genome_idx\t" + genome_idx + "\n")
        else:
            p.write("Genome_idx\t" + "None\n")
        p.write("Pam\t" + pam_char + "\n")
        p.write("Max_bulges\t" + str(bMax) + "\n")
        p.write("Mismatches\t" + str(mm) + "\n")
        p.write("DNA\t" + str(bDNA) + "\n")
        p.write("RNA\t" + str(bRNA) + "\n")
        # the binding total-edits cap the search actually used (the "Max edits" the
        # user set): the report + web read this; without it they showed "n/a".
        p.write("Max_total_edits\t" + str(max_total_edits) + "\n")
        # the reports read it from here (written only when given, as it is off by default)
        if max_degeneracy >= 0:
            p.write("Max_degeneracy\t" + str(max_degeneracy) + "\n")
        # the sites-only density guard's bits, -1 when off (the report reads it; the
        # guard's own BEDs say what it withheld)
        p.write("Sites_only_density_guard\t" + str(sites_only_guard) + "\n")
        # Persist the silent-prune WARN into the run sidecar so it reaches
        # .Params.txt -> report.zip. The parent-stdout WARN (printed earlier in
        # complete_search) is NOT captured: log_verbose.txt only redirects the child
        # job. generate_report reads .Params.txt as a kv sidecar AND bundles it
        # verbatim. Single physical line (no embedded newline) so the reader parses
        # it cleanly. Guarded by the SAME condition as the stdout WARN.
        if 0 <= max_total_edits < mm + bDNA + bRNA:
            p.write(
                "Pruning_note\t"
                + (
                    f"--max-total-edits {max_total_edits} is below the requested "
                    f"{mm}mm + {bDNA} DNA + {bRNA} RNA bulges = {mm + bDNA + bRNA} total "
                    f"edits; alignments needing more than {max_total_edits} COMBINED edits "
                    f"were PRUNED (e.g. a 5mm+2-bulge = 7-edit off-target is dropped). "
                    f"Raise --max-total-edits to {mm + bDNA + bRNA} to keep such deep "
                    f"off-targets."
                )
                + "\n"
            )
        if prune_notes:  # (a single physical line, as Pruning_note)
            p.write("Prune_pam_note\t" + " ".join(prune_notes) + "\n")
        if window_notes:  # (a single physical line, as Pruning_note)
            p.write("Indel_window_note\t" + " ".join(window_notes) + "\n")
        if wide_budget_note:  # the stdout WARNING above 1 DNA + 1 RNA bulge, kept with the run
            p.write("Bulge_budget_note\t" + wide_budget_note + "\n")
        if prune_pam:  # given, or taken by the search itself (the report says which)
            p.write("Prune_pam\t" + ("auto" if prune_auto else "given") + "\n")
        p.write("Annotation\t" + str(annotation_name) + "\n")
        p.write("Nuclease\t" + str(nuclease) + "\n")
        # p.write('Gecko\t' + str(gecko_comp) + '\n')
        p.write("Ref_comp\t" + str(ref_comparison) + "\n")
        # the ML off-target scorer that produced the second score column (CRISPR-Bulge)
        # + compute backend. generate-report + the web run as separate
        # invocations (env vars gone), so they read the active scorer from here to label
        # + threshold that column correctly.
        p.write("Scorer\t" + str(scorer) + "\n")
        p.write("Compute_backend\t" + str(compute_backend) + "\n")
        p.close()
    len_guide_sequence = total_pam_len - pam_len
    if sequence_use:
        guides = list()
        text_sequence = str()
        for line in open(sequence_file, "r"):
            text_sequence += line
        for name_and_seq in text_sequence.split(">"):
            if "" == name_and_seq:
                continue
            name = name_and_seq[: name_and_seq.find("\n")]
            seq = name_and_seq[name_and_seq.find("\n") :]
            # seq = seq.strip().split()
            # seq = ''.join(seq)
            seq = seq.strip()
            # name, seq = name_and_seq.strip().split('\n')
            if "chr" in seq:
                # extracted_seq = extract_seq.extractSequence(
                #         name, seq, genome_ref.replace(' ', '_'))
                for single_row in seq.split("\n"):
                    if "" == single_row:
                        continue
                    pieces_of_row = single_row.strip().split()
                    seq_to_extract = (
                        pieces_of_row[0]
                        + ":"
                        + pieces_of_row[1]
                        + "-"
                        + pieces_of_row[2]
                    )
                    extracted_seq = extractSequence(
                        name, seq_to_extract, genome_ref.replace(" ", "_")
                    )
                    guides.extend(
                        getGuides(
                            extracted_seq, pam_char, len_guide_sequence, pam_begin
                        )
                    )
            else:
                seq = seq.split()
                seq = "".join(seq)
                extracted_seq = seq.strip()
                guides.extend(
                    getGuides(extracted_seq, pam_char, len_guide_sequence, pam_begin)
                )
        temp_guides = list()
        for guide in guides:
            addN = "N" * pam_len
            if pam_begin:
                temp_guides.append(addN + guide)
            else:
                temp_guides.append(guide + addN)
        if len(temp_guides) > 1000000000:
            temp_guides = temp_guides[:1000000000]
        guides = temp_guides
        extracted_guides_file = open(outputfolder + "/guides.txt", "w")
        for guide in guides:
            extracted_guides_file.write(guide + "\n")
        extracted_guides_file.close()
    # print(guides)
    # exit(0)
    void_mail = "_"
    if sequence_use == False:
        # shutil (no shell) so a guide/output path containing spaces does not break
        shutil.copyfile(guidefile, os.path.join(outputfolder, "guides.txt"))

    # pre-flight input validation (lightweight tier, always on): catches
    # misconfigurations that would otherwise only surface deep into the run
    vcf_dataset_dirs = (
        resolve_vcf_dataset_dirs(vcfdir, current_working_directory) if variant else []
    )
    # (the listing of the samples lists taken without --samplesID is checked in a folder of
    # its own, gone once checked: the output folder gets it at the launch)
    checked_samples, samples_check_dir = samplefile, None
    if samples_taken:
        import tempfile
        samples_check_dir = tempfile.mkdtemp(prefix="crisprme_samples_",
                                             dir=_writable_tmp_base())
        checked_samples = _write_samples_list(samples_check_dir, samples_taken)
    try:
        validation_report = run_lightweight(
            genomedir,
            vcf_dataset_dirs,
            os.path.join(outputfolder, "guides.txt"),
            pamfile,
            gene_annotation,
            checked_samples,
            current_working_directory,
        )
    finally:
        if samples_check_dir:
            shutil.rmtree(samples_check_dir, ignore_errors=True)
    validation_report.write()

    # opt-in full-file scan (--full_input_validate): slower, so only runs on
    # request; still checked before the pipeline subprocess launches
    full_validation_report = None
    if full_input_validate and variant:
        full_validation_report = run_full(genomedir, vcf_dataset_dirs)
        full_validation_report.write()

    if validation_report.has_errors() or (
        full_validation_report is not None and full_validation_report.has_errors()
    ):
        # (what this run wrote into the output folder goes with it: the corrected command,
        # with the same --output, runs instead of stopping on a folder 'not empty')
        for name in (".command_line.txt", ".version.txt", "Params.txt", "guides.txt"):
            try:
                os.remove(os.path.join(outputfolder, name))
            except FileNotFoundError:
                pass
        sys.exit(1)

    # Pre-flight: a variant search needs a PREBUILT variant index. A fresh
    # `complete-search --vcf` with no prebuilt index falls back to a legacy on-demand
    # enrichment that produces a classic per-sample dict WITHOUT the dict-less tiers
    # (Tier-0 registry + Tier-1 genotype -- only build-index-only emits those), and whose
    # indel `log_indels` map does not reliably materialize -- so the variant/indel
    # post-analysis crashes ~30 min in with a cryptic `FileNotFoundError: log<chrom>.txt`.
    # Detect it up front by the presence of the POST-ANALYSIS tiers per dataset: the SNP
    # tier (per-sample `dictionaries_<vcf>/` OR dict-less `registry_<vcf>/`) AND the indel
    # coordinate map (`log_indels_<vcf>/`). NB: check the tiers, NOT an enriched-genome
    # dir -- a dict-less DOWNLOAD ships the search index (`genome_library/`) + tiers but
    # not the `Genomes/<ref>+<vcf>` enrichment intermediate, so an enriched-genome check
    # would false-fire on legit downloaded installs. The source VCFs are not shipped with
    # the index, so a dict-less variant index cannot be built on demand -- download it, or
    # build-index-only first. Override for advanced / legacy on-demand builds with
    # CRISPRME_ALLOW_ONDEMAND_BUILD=1.
    if variant:
        # build-index-only writes some of a dataset's outputs in place, chromosome by
        # chromosome, after its dictionaries are there, and marks each meanwhile
        # (_mark_unfinished): a run stopped there leaves a part of it that looks whole,
        # and this search would use it as if it were, with no error. Refuse it until a
        # build-index-only run has finished it (with or without the override below).
        # The parts: the dict-less tiers, the indel genotype store (read for the SNP+indel
        # co-occurrence only), the enrichment, and the fake-indel genome, which a search
        # reads only to build the INDELS index it does not find (the search script
        # refuses its mark there too, at STEP 2.3): unfinished_marks.dataset_parts, which
        # complete-test's one-chromosome smoke checks too.
        import unfinished_marks as _um

        _genome = os.path.basename(os.path.normpath(genomedir))
        for _vdir in vcf_dataset_dirs:
            _vn = os.path.basename(os.path.normpath(_vdir))
            # (in the libraries the search script reads a variant index from)
            _in_place = any(_um.indels_index_in_place(
                _lib, f"{_genome}+{_vn}", pam_char, bMax + 1, prune_pam, not pam_begin)
                for _lib in _variant_libraries(index_path))
            for _part, _what, _rerun in _um.dataset_parts(current_working_directory,
                                                          _genome, _vn, _in_place):
                _refuse_unfinished(_part, _what, _rerun)
    if variant and not os.environ.get("CRISPRME_ALLOW_ONDEMAND_BUILD"):
        _dict_root = os.path.join(current_working_directory, "Dictionaries")
        _missing = []
        for _vdir in vcf_dataset_dirs:
            _vn = os.path.basename(os.path.normpath(_vdir))
            _have_snp = os.path.isdir(
                os.path.join(_dict_root, f"dictionaries_{_vn}")
            ) or os.path.isdir(os.path.join(_dict_root, f"registry_{_vn}"))
            _have_indel = os.path.isdir(os.path.join(_dict_root, f"log_indels_{_vn}"))
            if not (_have_snp and _have_indel):
                _missing.append(_vn)
        # (a dataset whose variant index the --index-path library holds: its dictionaries
        # are not there for a search, which reads them from the working directory, as it
        # reads the dataset's sample list and VCF folder; IDX-17 c)
        _elsewhere = _variant_index_elsewhere(index_path, genome_ref, _missing)
        if _elsewhere:
            error(
                f"The variant index of {', '.join(_elsewhere)} is in --index-path {index_path}, "
                f"but a search reads a dataset's dictionaries (Dictionaries/registry_<dataset> "
                f"or dictionaries_<dataset>, and log_indels_<dataset>), its sample list and its "
                f"VCF folder from the working directory, {current_working_directory.rstrip('/')}"
                f", which holds none of {', '.join(_elsewhere)}'s: run the search from the "
                f"folder that holds them (the one the index was downloaded into, "
                f"{os.path.dirname(os.path.normpath(index_path))}, for a download), or "
                f"download them here (crisprme.py download --what index --index-name <the "
                f"index>)"
            )
        if _missing:
            error(
                "No prebuilt variant index found for: %s.\n\n"
                "`complete-search --vcf` needs a dataset's dictionaries first -- the "
                "dict-less tiers (registry/genotype) and the indel coordinate map are "
                "produced only at build time, and the source VCFs are not shipped with the "
                "index. Build or download the index FIRST, then re-run complete-search:\n\n"
                "  download a prebuilt index (recommended):\n"
                "    crisprme.py download --what index --index-name "
                "20-NRR_3_hg38+hg38_HGDP1kGP --path .\n"
                "    (recommended default: phased HGDP + 1000 Genomes, 4,091 samples, "
                "CONFIRMED carriers)\n\n"
                "  or build it locally (source VCFs required):\n"
                "    crisprme.py build-index-only --genome %s --vcf %s --samplesID "
                "<samplesID> --pam %s --bDNA <N> --bRNA <N>\n\n"
                "then:\n"
                "    crisprme.py complete-search ... --index-path genome_library\n\n"
                "(advanced: set CRISPRME_ALLOW_ONDEMAND_BUILD=1 to force the legacy "
                "on-demand build, which produces a classic dict-only index and may fail "
                "the indel post-analysis.)"
                % (", ".join(_missing), genomedir, vcfdir, pamfile)
            )

        # SNP+indel co-occurrence needs the dict-less registry tier SPECIFICALLY (the
        # guard above accepts EITHER the classic per-sample dict OR the registry). A
        # classic-dict-only index (e.g. a local build-index-only run WITHOUT --samplesID)
        # passes the guard but then reports NO co-occurrence -- previously silent. Warn once.
        _cooc_on = os.environ.get("CRISPRME_INDEL_SNP", "1") in ("1", "true", "True", "yes")
        if _cooc_on:
            _no_reg = [
                os.path.basename(os.path.normpath(_v))
                for _v in vcf_dataset_dirs
                if not os.path.isdir(
                    os.path.join(
                        _dict_root, "registry_" + os.path.basename(os.path.normpath(_v))
                    )
                )
            ]
            # A genotyped dataset's phased indel genotype store has been written since 2.5.0,
            # by build-index-only and now by a search that enriches a dataset itself. Without
            # it the index, and the fake-indel genome it was built from, are older than the
            # SNP overlay: it can be blind to a SNP beside an indel, with no other sign.
            _no_store = [
                _vn for _vn in (os.path.basename(os.path.normpath(_v)) for _v in vcf_dataset_dirs)
                if not os.path.isdir(os.path.join(_dict_root, f"indel_genotypes_{_vn}"))
                and (os.path.isdir(os.path.join(_dict_root, f"genotypes_{_vn}"))
                     or not os.path.isdir(os.path.join(_dict_root, f"registry_{_vn}")))
                and (os.path.isdir(os.path.join(current_working_directory, "Genomes",
                                                f"{genome_ref}+{_vn}"))
                     or not any(f.endswith(".vcf.gz") for f in _listdir(
                         os.path.join(current_working_directory, "VCFs", _vn))))
            ]
            if _no_store:
                print(
                    "WARNING [complete-search]: no phased indel genotype store (Dictionaries/"
                    "indel_genotypes_<vcf>/) for: %s. The carriers of an off-target that needs "
                    "an indel and a SNP beside it are not phased, and an index built before "
                    "2.5.0 may miss such off-targets altogether. To cover them, run "
                    "build-index-only with the dataset's VCFs: it adds the SNP codes, and builds "
                    "the INDELS index again if it needs them." % ", ".join(_no_store),
                    flush=True,
                )
            if _no_reg:
                print(
                    "WARNING [complete-search]: SNP+indel co-occurrence is ON but the "
                    "dict-less registry tier (registry_<vcf>/) is missing for: %s. This "
                    "index has only the classic per-sample dict, so an off-target that needs "
                    "an indel and a SNP beside it is reported, but the co-occurrence table "
                    "(*.indel_snp_cooc.tsv) and its report section are NOT written (not an "
                    "error -- the rest of the search runs normally). To enable them, download "
                    "the index from HuggingFace or rebuild with build-index-only --samplesID."
                    % ", ".join(_no_reg)
                )

    # The CONFIRMED/PUTATIVE cis phasing, the SNP+SNP co-occurrence and the exact joint AF
    # come from the dict-less tiers (registry_<vcf>/, genotypes_<vcf>/). An index without
    # either -- built without --samplesID, as the benchmark complete-test builds its own --
    # has only the classic per-sample dictionaries, which name the carriers, each SNP with
    # the AF that CRISPRitz add-variants copied into them from the VCF (in either mode; an
    # indel has the AF it copied into the indel log, as on any index; none, on an index
    # CRISPRitz 2.9.1 or earlier built, for a record whose INFO has AF at another place
    # than the VCF's first record: METHODS section 8),
    # and no more. (Since 2.10.0 their per-sample post-analysis gives a window denser than
    # CRISPRME_IUPAC_CAP as the haplotypes its carriers have, as on the tiers, no longer by
    # a greedy alignment: new_simple_analysis.py.) (each dataset once: a --vcf list may
    # name one twice) A sites-only dataset without them (its VCFs have no sample columns)
    # is in neither list: its dictionaries name no carrier, and a search reports a
    # sites-only VCF's variants only with a registry's allele frequencies
    # (docs/DESIGN_mega_index.md), so it reports none of its variants, in either mode --
    # what the banner and the report say of the others does not hold of it, and none of
    # the rows is its.
    _searched, _untiered = [], []
    if variant:
        _dict_root = os.path.join(current_working_directory, "Dictionaries")
        for _vn in dict.fromkeys(os.path.basename(os.path.normpath(_v))
                                 for _v in vcf_dataset_dirs):
            if any(os.path.isdir(os.path.join(_dict_root, f"{_tier}_{_vn}"))
                   for _tier in ("registry", "genotypes")):
                _searched.append(_vn)
            elif not _sites_only_vcfs(os.path.join(current_working_directory, "VCFs", _vn)):
                _searched.append(_vn)
                _untiered.append(_vn)
    _one = len(_untiered) == 1
    if population_level and variant:
        print(
            "[complete-search] POPULATION-LEVEL analysis: the SNP variant post-analysis "
            "reports one WORST-POSSIBLE off-target per variant window (no 2^k haplotype "
            "enumeration; rows are worst-possible / PUTATIVE, not per-sample phased). CFD is the "
            "EXACT worst case -- a safe actionable gate (genome-wide validation: 0 CFD>=0.2 loci "
            "lost or demoted vs the per-sample path). CRISPR-Bulge is a best-effort SCREEN "
            "(worst case over the emitted representatives, not an exhaustive per-haplotype search). "
            "**Per-sample carriers, CONFIRMED cis phasing and exact joint AF are NOT "
            "computed** -- re-run with --per-sample for that per-sample resolution on a genotyped "
            "panel (recommended for clinical validation). "
            # which --per-sample cannot give on a dataset without the tiers
            + (f"On {', '.join(_untiered)}, which {'has' if _one else 'have'} no dict-less "
               f"tiers (Dictionaries/registry_<vcf>/ and genotypes_<vcf>/), only the classic "
               f"per-sample dictionaries, --per-sample names the carrier samples only: the "
               f"CONFIRMED/PUTATIVE cis phasing and the exact joint AF come from those tiers, "
               f"and in either mode {'its' if _one else 'their'} variants' allele frequencies "
               f"are the AF of those dictionaries (an indel's, of the index's indel log), which "
               f"CRISPRitz add-variants copied from {'its VCF' if _one else 'their VCFs'} (a "
               f"variant whose AF they give as 0, or not at all, has no frequency). "
               f"To get the tiers, rebuild "
               f"the index with build-index-only --samplesID, or download a prebuilt one "
               f"(crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP). "
               if _untiered else "")
            + "SNP+indel co-occurrence is UNCHANGED "
            "(the indel cis-phasing pass is unaffected). See METHODS.md, 'Context-aware analysis mode'."
        )
    elif variant:
        _why = "--per-sample" if _force_ps else "the default on this phased genotyped index"
        if _untiered:
            print(
                f"[complete-search] PER-SAMPLE analysis ({_why}): resolving per-sample "
                f"genotypes into named carrier samples only for {', '.join(_untiered)}, which "
                f"{'has' if _one else 'have'} no dict-less tiers (Dictionaries/registry_<vcf>/ "
                f"and genotypes_<vcf>/), only the classic per-sample dictionaries: the "
                f"CONFIRMED/PUTATIVE cis phasing, the SNP+SNP co-occurrence and the exact "
                f"joint AF come from those tiers, and none of them is reported for "
                f"{'its' if _one else 'their'} variants, whose allele frequencies are the AF of "
                f"those dictionaries (an indel's, of the index's indel log), which CRISPRitz "
                f"add-variants copied from {'its VCF' if _one else 'their VCFs'}: a variant whose "
                f"AF they give as 0, or not at all, has no frequency. "
                f"To get the tiers, rebuild the index with build-index-only "
                f"--samplesID, or download a prebuilt one (crisprme.py download --what index "
                f"--index-name 20-NRR_3_hg38+hg38_HGDP1kGP). {_per_sample_post_analysis_note()}"
            )
        else:
            print(
                "[complete-search] PER-SAMPLE analysis (%s): resolving per-sample genotypes "
                "into observed haplotypes -- CONFIRMED cis phasing, named carrier samples and exact "
                "joint AF. Requires a genotyped index (sites-only panels have no genotypes to resolve "
                "-- the population-level analysis runs instead). %s"
                % (_why, _per_sample_post_analysis_note())
            )
    # the pre-flight has passed: the samples lists taken without --samplesID, for the pipeline
    if samples_taken:
        samplefile = _write_samples_list(outputfolder, samples_taken)
    # record the resolved search mode so generate-report can surface it (the report note).
    try:
        with open(os.path.join(outputfolder, ".search_mode"), "w") as _sm:
            _sm.write("per-sample" if per_sample else "population-level")
    except OSError:
        pass
    # and the datasets its banner names as having no dict-less tiers, one per line, so
    # that the report says what the banner says of them, in either mode: it cannot tell
    # from the results, nor from the install, whose index can have the tiers by the time
    # the report is built again. Beside them, every dataset it searches but a sites-only
    # one without the tiers, which gives no row (.variant_datasets): no column says which
    # dataset a row comes from, and two datasets can name the same samples, so what holds
    # of their rows alone the report says of a row only when they are all of them.
    if variant and _untiered:
        try:
            with open(os.path.join(outputfolder, ".untiered_datasets"), "w") as _ud:
                _ud.write("".join(f"{_vn}\n" for _vn in _untiered))
            with open(os.path.join(outputfolder, ".variant_datasets"), "w") as _vd:
                _vd.write("".join(f"{_vn}\n" for _vn in _searched))
        except OSError:
            pass
    # record whether alternative (non-best) alignments were emitted, so generate-report can
    # note their absence in a population-level run (and how to get them).
    try:
        with open(os.path.join(outputfolder, ".alt_mode"), "w") as _am:
            _am.write("alt-alignments" if emit_alt else "no-alt-alignments")
    except OSError:
        pass
    print(
        f"Launching job {outputfolder}. The stdout is redirected in log_verbose.txt and stderr is redirected in log_error.txt"
    )
    # start search with set parameters
    with open(f"{outputfolder}/log_verbose.txt", "w") as log_verbose:
        with open(f"{outputfolder}/log_error.txt", "w") as log_error:
            crisprme_run = (
                f"{os.path.join(script_path, 'submit_job_automated_new_multiple_vcfs.sh')} "
                f"{genomedir} {vcfdir} {os.path.join(outputfolder, 'guides.txt')} "
                f"{pamfile} {annotationfile} {samplefile} {bMax + 1} {mm} {bDNA} {bRNA} "
                f"{merge_t} {outputfolder} {script_path} {thread} {current_working_directory} "
                f"{gene_annotation} {void_mail} {base_start} {base_end} {base_set} "
                f"{sorting_criteria_scoring} {sorting_criteria} {cicd_test} "
                f"{vcf_filter_pass_values} {index_path} {max_total_edits} "
                # "auto" where this search took the flag by itself, so that the run's
                # record of the indexes it searched says so, as it does for a web search,
                # where the script decides it
                f"{'auto' if prune_auto else 1 if prune_pam else 0}"
            )
            # The pipeline reads the annotation temp folders until it ends, so they are
            # not removed (_run_and_remove_annotation_tmpdirs) unless it is known to have
            # ended: an exit of its own (0-128), which comes after it has waited for every
            # worker. On a Ctrl-C subprocess.call kills only its /bin/sh: dash does not
            # exec the pipeline, which runs on; bash does, so the kill ends the pipeline's
            # own bash and the step it was running runs on. A signal that killed its bash
            # (128 + N through dash, -N where /bin/sh is bash) or that sh (-N) can likewise
            # leave it, or its workers, running on them.
            handed_over = _ANNOTATION_TMPDIRS[:]
            del _ANNOTATION_TMPDIRS[:]
            code = subprocess.call(
                crisprme_run, shell=True, stderr=log_error, stdout=log_verbose
            )
            if 0 <= code <= 128:
                _ANNOTATION_TMPDIRS.extend(handed_over)
                if record_index_source:  # the index it built, if any, is whole
                    # (under the name a search builds it: index_fit.index_name)
                    _record_built_index_source(
                        outputfolder, genomedir,
                        index_fit.index_name(pam_char, bMax + 1, genome_ref,
                                             total_pam_len - pam_len, not pam_begin)
                    )
            if code != 0:
                # surface WHERE it failed + the actual error, not just "failed", and end
                # there with exit status 1: the summary names the error log, and a
                # traceback after it would only bury it
                sys.stderr.write(
                    "\nCRISPRme run failed.\n"
                    + summarize_pipeline_failure(outputfolder)
                    + "\n"
                )
                sys.exit(1)
            # subprocess.run([script_path+'./submit_job_automated_new_multiple_vcfs.sh', str(genomedir), str(vcfdir), str(outputfolder)+"/guides.txt", str(pamfile), str(annotationfile), str(
            #     samplefile), str(bMax), str(mm), str(bDNA), str(bRNA), str(merge_t), str(outputfolder), str(script_path), str(thread), str(current_working_directory), str(gene_annotation),void_mail,str(base_start),str(base_end),str(base_set)], stdout=log_verbose, stderr=log_error)
    # else:
    #     with open(f"{outputfolder}/log_verbose.txt", 'w') as log_verbose:
    #         with open(f"{outputfolder}/log_error.txt", 'w') as log_error:
    #             subprocess.run([script_path+'./submit_job_automated_new_multiple_vcfs.sh', str(genomedir), '_', str(outputfolder)+"/guides.txt", str(pamfile), str(annotationfile), str(script_path+'vuoto.txt'),
    #                             str(bMax), str(mm), str(bDNA), str(bRNA), str(merge_t), str(outputfolder), str(script_path), str(thread), str(current_working_directory), str(gene_annotation),void_mail,str(base_start),str(base_end),str(base_set)], stdout=log_verbose, stderr=log_error)
    # change name of guide and param files to hidden
    os.system(f"mv {outputfolder}/guides.txt {outputfolder}/.guides.txt")
    os.system(f"mv {outputfolder}/Params.txt {outputfolder}/.Params.txt")


def print_help_build_index() -> None:
    """Prints detailed help information for the build-index-only functionality.

    Outputs a description of the index-build step and lists all available
    command-line options to stderr, then exits the program.
    """
    sys.stderr.write(
        "The build-index-only functionality pre-builds the CRISPRitz reference "
        "genome index that bulge-enabled searches rely on, WITHOUT running a "
        "search. The index is written under <path>/genome_library/ and is then "
        "reused automatically by any later 'complete-search' run (launched from "
        "the same working directory, or pointed at it with --index-path) that "
        "uses the same genome, PAM and bulge settings. Building the index once "
        "and reusing it avoids repeating the single most expensive step across "
        "many searches, and lets an index be staged (or downloaded) ahead of "
        "time on a large machine. It is named <guide>-<PAM>_<bulges+1>_<genome> "
        "(<PAM>-<guide>_... for a PAM on the 5' side of the guide; e.g. "
        "20-NRR_3_hg38), as a search names one it builds: the indexes of one PAM for "
        "the two sides of the guide, or for two guide lengths, live in one library. "
        "An index in place under the older name, <PAM>_<bulges+1>_<genome>, that is "
        "this one is kept.\n"
    )
    sys.stderr.write(
        "Options:\n"
        "\t--genome, specify the reference genome folder [REQUIRED]\n"
        "\t--pam, specify a file containing the PAM sequence [REQUIRED]\n"
        "\t--bDNA, number of DNA bulges the index must support [OPTIONAL, "
        "default 0; a search's default budget, 1 DNA + 1 RNA bulge, needs an index of at "
        "least 1 + 1 (N = 2), and the web's ceiling of 2 + 2 one of N = 3, as the "
        "published indexes are]\n"
        "\t--bRNA, number of RNA bulges the index must support [OPTIONAL, "
        "default 0]\n"
        "\t--thread, set number of threads to use [default: 8]\n"
        "\t--vcf, a VCF dataset directory (e.g. VCFs/hg38_HGDP1kGP, which "
        "'download --what vcf --dataset hg38_HGDP1kGP' fetches) OR a config file "
        "listing one VCF folder name under VCFs/ (the same --vcf form "
        "complete-search accepts; the listing must name exactly one dataset). "
        "When given, also pre-builds the variant-aware index: enriches the genome "
        "with the VCF and indexes the enriched (SNP) and indels genomes, so the "
        "first variant-aware search does not pay the enrichment/indexing cost "
        "[OPTIONAL]\n"
        "\t--samplesID, a listing file (one samplesID filename per line, under "
        "samplesIDs/: for VCFs/hg38_HGDP1kGP the one line "
        "hg38_HGDP1kGP.samplesID.txt; a panel merged from several datasets lists "
        "each dataset's file). When given "
        "with --vcf, the build ALSO emits the additive dictless tiers (Tier-0 "
        "registry + Tier-1 genotype store) per chromosome alongside the dicts, so "
        "the built index carries the fast-post-analysis tiers; omit to build dicts "
        "only [OPTIONAL]\n"
        "\t--path, working directory under which genome_library/ is created "
        "[OPTIONAL, default: current directory]\n"
        "\t--name, human-friendly label for the finished index, written to a "
        "'.display_label' sidecar so the web index list / search form show it "
        "instead of the auto <motif>_<N>_<genome> name (falls back to the "
        "convention when omitted) [OPTIONAL]\n"
    )
    sys.exit(1)


def _write_display_label(index_dir: str, label: "str | None") -> None:
    """Persists an optional human-friendly label for a built index.

    Writes ``<index_dir>/.display_label`` when a non-empty ``label`` is given so
    the web index list / search form (pages_utils.get_available_indexes) shows it
    instead of the auto <motif>_<N>_<genome> convention. A no-op for a blank/None
    label, so the convention-based fallback stays the default. Publishing bundles
    the sidecar into the HF tarball (crisprme_hf.publish_index).
    """
    if not label or not label.strip():
        return
    if not os.path.isdir(index_dir):
        return
    try:
        with open(os.path.join(index_dir, ".display_label"), "w") as fd:
            fd.write(label.strip() + "\n")
    except OSError as exc:  # non-fatal: the index is built, only the label failed
        sys.stderr.write(f"Warning: could not write index display label: {exc}\n")


def _db_name_from_samplesid(samples_filename: str) -> str:
    """Derive a clean per-database label from a samplesID filename.

    The label is used ONLY as the dataset-provenance name carried in the Tier-0 /
    Tier-1 per-sample meta (``read_samplesid(path, database)``), so it just needs to
    be stable and human-readable. samplesID files ship under a few conventions
    (``hg38_1000G.samplesID.txt``, ``samplesIDs.HGDP.txt``, ``HGDP.samplesID.txt``),
    so strip the common ``samplesID(s)`` token and the reference-genome prefix and
    keep the meaningful middle (e.g. "1000G", "HGDP", "gnomad.v41"). Never fails:
    falls back to the bare basename.
    """
    base = os.path.basename(samples_filename).strip()
    # drop a trailing .txt / .txt.gz
    for suf in (".txt.gz", ".txt", ".gz"):
        if base.endswith(suf):
            base = base[: -len(suf)]
            break
    # drop the samplesID token wherever it sits (prefix "samplesIDs.", infix
    # ".samplesID", suffix ".samplesID")
    for tok in ("samplesIDs.", "samplesIDs_", "samplesID."):
        if base.startswith(tok):
            base = base[len(tok):]
    for tok in (".samplesID", "_samplesID", ".samplesIDs", "_samplesIDs"):
        base = base.replace(tok, "")
    # drop a leading reference-genome token like "hg38_"
    for ref_tok in ("hg38_", "hg19_", "GRCh38_", "GRCh37_", "T2T_", "mm10_", "mm39_"):
        if base.startswith(ref_tok):
            base = base[len(ref_tok):]
            break
    base = base.strip("._-")
    return base or os.path.basename(samples_filename)


def _build_db_to_samplesid(samples_listing: str, workdir: str):
    """Build the ORDERED {db_name: samplesID_path} map for tier emission.

    ``samples_listing`` is the ``--samplesID`` LISTING file (the SAME format
    complete-search uses: one samplesID FILENAME per line, each resolved under
    ``<workdir>/samplesIDs/``). For the combined 1000G+HGDP panel this lists BOTH
    files, so the returned map has BOTH entries (order preserved). Blank lines and
    ``#`` comment lines are skipped. Returns {} if nothing usable is found (the
    caller then skips tier emission -- additive, never fatal). Missing listed files
    are noted to STDOUT and skipped (a partial map still emits usable tiers).
    """
    import collections

    db_map = collections.OrderedDict()
    if not samples_listing or not os.path.isfile(samples_listing):
        return db_map
    samples_dir = os.path.join(workdir, "samplesIDs")
    with open(samples_listing) as fh:
        for line in fh:
            name = line.strip()
            if not name or name.startswith("#"):
                continue
            # accept either a bare filename (resolved under samplesIDs/) or an
            # already-absolute/relative path that exists as given.
            candidate = name
            if not os.path.isabs(candidate) or not os.path.isfile(candidate):
                under_dir = os.path.join(samples_dir, name)
                if os.path.isfile(under_dir):
                    candidate = under_dir
            if not os.path.isfile(candidate):
                print(
                    "build-index-only: NOTE samplesID entry %r not found under "
                    "%s (skipping it for tier emission)" % (name, samples_dir),
                    flush=True,
                )
                continue
            db_name = _db_name_from_samplesid(name)
            if db_name in db_map:
                # Two samplesID files reduced to the SAME dataset label. Overwriting
                # silently would drop the earlier dataset's per-sample provenance
                # (violating "never conflate datasets") -- make it VISIBLE on stdout.
                print(
                    "build-index-only: NOTE two samplesID files map to the same "
                    "dataset label %r (%r overwrites the earlier entry); per-sample "
                    "provenance for the earlier dataset would be lost -- give the "
                    "files distinct names to keep datasets separate." % (db_name, name),
                    flush=True,
                )
            db_map[db_name] = os.path.abspath(candidate)
    return db_map


def _emit_combined_samplesid(workdir, vcf_name, genome_ref, db_to_samplesid):
    """Emit the combined ``samplesIDs/<vcf_name>.samplesID.txt`` for a MERGED
    variant index into the install, reusing the ONE union implementation
    (:func:`crisprme_hf.synthesize_combined_samplesid`).

    This is the build-side complement of the download-side synthesizer: a user
    who BUILDS + PUBLISHES their own merged index must ship the combined
    samplesID so ``download --what index`` + search is self-complete (the
    search's ``--samplesID`` listing expects that single combined file, and the
    download-side generation only unions per-db files that are already on HF).

    ``db_to_samplesid`` is the ORDERED ``{db_label: samplesID_path}`` map already
    computed by :func:`_build_db_to_samplesid` (reused, never recomputed). The map
    KEYS are clean db labels (``1000G``, ``HGDP``) but the map VALUES may point at
    arbitrarily-named source files (e.g. ``samplesIDs.HGDP.txt``); the shared
    synthesizer keys off the STRICT ``<ref>_<db>.samplesID.txt`` convention, so we
    first copy each per-db source into ``samplesIDs/`` under that CANONICAL name
    (only when absent — never clobber a shipped file), then call the synthesizer.

    NO-OP (returns ``None``) when the map has < 2 usable datasets (single dataset
    => no combined file is needed; the per-db list IS the search's samplesID) — the
    exact guard the synthesizer no-ops on. Fully guarded: any error is reported to
    STDOUT (stderr is fatal in the post-analysis context) and swallowed so a build
    never aborts over this additive convenience file -- but a full disk or quota, an
    I/O error or no memory left, which fails the build (each file is written whole or
    not at all). Returns the written combined path, or ``None`` (no-op / already
    present / a component missing).
    """
    try:
        # Gate: only a MERGED panel (>= 2 datasets) needs a combined file. A single
        # entry (or two files collapsing to one label) => single dataset => NO-OP.
        if not db_to_samplesid or len(db_to_samplesid) < 2:
            return None
        import shutil as _shutil

        sdir = os.path.join(workdir, "samplesIDs")
        os.makedirs(sdir, exist_ok=True)
        # Normalize the per-db source files to the strict canonical names the
        # shared synthesizer resolves by (<ref>_<db>.samplesID.txt). Copy in only
        # when the canonical target is absent, so a shipped file is never touched.
        for db_label, src in db_to_samplesid.items():
            canonical = os.path.join(sdir, f"{genome_ref}_{db_label}.samplesID.txt")
            if not os.path.isfile(canonical) and os.path.isfile(src):
                # through a hidden temporary file renamed into place, as the synthesizer
                # writes: one that a full disk or a kill cut short would be taken for
                # whole by every later run (the test above) and unioned
                _tmp = os.path.join(sdir, f".{os.path.basename(canonical)}.{os.getpid()}.tmp")
                try:
                    _shutil.copy2(src, _tmp)
                    os.replace(_tmp, canonical)
                finally:
                    if os.path.lexists(_tmp):
                        os.remove(_tmp)
        # Single implementation of the union (header-less, dedup by SAMPLE_ID,
        # stable dataset order) — mirrors pages/main_page._ensure_samplesid.
        written = synthesize_combined_samplesid(workdir, vcf_name, ref=genome_ref)
        if written:
            print(
                f"build-index-only: wrote combined samplesID "
                f"{os.path.basename(written)} into {sdir} (union of "
                f"{', '.join(db_to_samplesid)}); a published index is now "
                f"self-complete for search.",
                flush=True,
            )
        else:
            print(
                f"build-index-only: combined samplesID for {vcf_name} not "
                f"synthesized (already present, single dataset, or a per-db "
                f"component missing) -> no-op.",
                flush=True,
            )
        return written
    except Exception as _sid_err:  # additive convenience -> never abort a build
        # but for a full disk or quota, an I/O error or no memory left, which left
        # nothing written (as the tiers' emitters have them, ends_the_build): the run
        # fails, to be run again once that is fixed, rather than end as done without
        # the files a merged search needs
        import errno as _errno
        if isinstance(_sid_err, MemoryError) or (isinstance(_sid_err, OSError) and _sid_err.errno
                                                 in (_errno.ENOSPC, _errno.EDQUOT, _errno.EIO)):
            error(
                f"Writing the samplesID files of {vcf_name} into "
                f"{os.path.join(workdir, 'samplesIDs')} failed "
                f"({str(_sid_err) or type(_sid_err).__name__}): run build-index-only again "
                f"once that is fixed, which writes them."
            )
        print(
            f"WARNING [build-index-only]: could not emit combined samplesID for "
            f"{vcf_name} ({_sid_err}); the index/dicts are still built. Provide "
            f"samplesIDs/{vcf_name}.samplesID.txt manually if a merged search "
            f"needs it.",
            flush=True,
        )
        return None


def _write_pam_build(index_dir: str, pamfile: str) -> None:
    """Records the PAM an index was built with, into ``<index_dir>/.pam_build``.

    A CRISPRitz index is built over k-mers of an exact length + PAM orientation, so
    it can only search PAMs of matching geometry. Persisting the source PAM's name
    and geometry (``<pam_name> <seq_len> <pam_pos>``) lets the web PAM selector
    (pages_utils.get_pam_options / index_build_pam) offer only compatible PAMs —
    critical for pamless (NNN) indexes, which otherwise look like they serve every
    PAM. The sidecar lives inside the index dir, so it travels in the publish
    tarball and download automatically. Non-fatal on any error. An index in place that
    was built for another guide length keeps its record: this PAM file does not describe
    it (a longer build, which serves a shorter guide: _refuse_short_build stops the rest);
    nor is it recorded on one whose .bin headers record the other side of the guide (index
    format 2: _refuse_other_side_build stops the run first).
    """
    if not os.path.isdir(index_dir):
        return
    try:
        with open(pamfile) as fh:
            parts = fh.readline().split()
        seq, pos = parts[0], int(parts[1])
        built = index_fit.built_guide_len(index_dir)
        if built and built != len(seq) - abs(pos):
            return
        five_prime = index_fit.built_five_prime(index_dir)
        if five_prime is not None and five_prime != (pos < 0):
            return
        name = os.path.splitext(os.path.basename(pamfile))[0]
        with open(os.path.join(index_dir, ".pam_build"), "w") as fd:
            fd.write(f"{name} {len(seq)} {pos}\n")
    except (OSError, ValueError, IndexError) as exc:
        sys.stderr.write(f"Warning: could not write index PAM provenance: {exc}\n")


def _indel_log_window(log_dir: str, subdir: str):
    """The fake-indel windows (left, right) the indel log of the chromosome of INDELS
    sub-index ``subdir`` (<PAM>_<N>_fake<chrom>) records in ``log_dir``, the windows its
    fake-indel genome holds (indel_window): None where the log is not there, holds no row,
    or holds two widths."""
    chrom = subdir.rsplit("_fake", 1)[-1]
    path = indel_window.log_path(log_dir, chrom)
    try:
        found = indel_window.log_windows(path) if path else set()
    except (OSError, ValueError, EOFError):
        return None
    return next(iter(found)) if len(found) == 1 else None


def _indel_window_notes(dataset_dirs: List[str], target_len: int, bdna: int,
                        genome_ref: "Optional[str]" = None, index_path: str = "_") -> List[str]:
    """What complete-search says of each variant dataset of ``dataset_dirs`` whose
    fake-indel windows hold no target of ``target_len`` bases (guide and PAM) with ``bdna``
    DNA bulges that holds an indel (indel_window.target_note): the windows its indel logs
    record (Dictionaries/log_indels_<dataset>), each width once; for a dataset with no logs
    yet, which the search enriches itself, those the installed CRISPRitz writes. How a
    sites-only dataset gets wider windows is not by enriching it again
    (indel_window.sites_only, sites_only_way), and its kit in place goes first, each part
    named by absolute path: of the working directory and genome ``genome_ref``, its indexes
    in the --index-path library ``index_path`` too ("_": none) (indel_window.kit_removal;
    the note named none of it up to the review of wave 1c-a, W1C-B1)."""
    notes = []
    for d in dataset_dirs:
        name = os.path.basename(os.path.normpath(d))
        logs = os.path.join(current_working_directory, "Dictionaries", f"log_indels_{name}")
        if os.path.isdir(logs):
            try:
                widths = set().union(*indel_window.dataset_windows(logs).values())
            except (OSError, ValueError, EOFError):
                widths = set()
        else:
            widths = {indel_window.engine_window()}
        sites = None  # (read once a note is due: indel_window.sites_only)
        for w in sorted(widths):
            if not indel_window.target_note(w, target_len, bdna, "complete-search", name):
                continue
            if sites is None:
                sites = indel_window.sites_only(current_working_directory, name, d)
            notes.append(indel_window.target_note(
                w, target_len, bdna, "complete-search", name, sites,
                os.path.normpath(current_working_directory), genome_ref,
                [index_path] if index_path not in (None, "", "_") else []))
    return notes


def _enrichment_window_notes(enriched: str, indels_out: str, log_dir: str, genome_ref: str,
                             vcf_name: str, reused: bool = True,
                             building: Tuple[str, ...] = (),
                             vcf_dir: "Optional[str]" = None) -> List[str]:
    """What build-index-only says of the enrichment its index is built on: one in place
    (``reused``: this run did not make it) whose fake-indel windows, which its indel logs
    ``log_dir`` record (indel_window), are of another width than those the installed
    CRISPRitz writes (indel_window.engine_window), a WARNING per width, naming the longest
    target (guide, PAM and DNA bulges) its windows hold, and how to enrich the dataset
    again: by removing all that comes from that enrichment (indel_window.enrichment_stores:
    its genomes, dictionaries, indel logs and dict-less tiers, and every index of the dataset
    in the working directory's genome_library, with ``building``, the indexes this run builds
    from it next), by absolute path. An enrichment of another CRISPRitz differs in its SNPs
    too, and a store of it left beside a new one -- its variant index, its tiers -- would be
    searched with the new one: the advice removed only its genomes and INDELS indexes (the
    latter by a path relative to the shell's directory, which may not be the working
    directory, --path), and the dataset enriched anew kept the variant index and the tiers
    of the earlier one. Either way, one WARNING for each INDELS index of the dataset in the
    working directory's genome_library built from windows those logs do not record (an
    index kept beside an enrichment made again), which every search refuses. Nothing for an
    enrichment of the installed CRISPRitz's windows whose indexes agree with its logs. A
    sites-only dataset (indel_window.sites_only: ``vcf_dir`` its VCFs, which name no sample;
    the mega) is not enriched again that way, as no enrichment of its VCFs writes a window:
    its windows come from its enriched-genome kit, and the WARNING says to install its
    archive and kit of CRISPRme 2.10.0, or to build that kit again, in place of what it names
    (indel_window.sites_only_way); its registry, built from its VCFs' INFO AF fields, is not
    named (indel_window.enrichment_stores)."""
    engine = indel_window.engine_window()
    try:
        widths = set().union(*indel_window.dataset_windows(log_dir).values()) if reused \
            else set()
    except (OSError, ValueError, EOFError):
        widths = set()
    notes = []
    workdir = os.path.dirname(os.path.dirname(enriched))
    library = os.path.join(workdir, "genome_library")
    # (all that comes from the enrichment in place, there or to be built by this run: each
    # once, by absolute path, for a shell in any directory)
    _stores = indel_window.enrichment_stores(workdir, genome_ref, vcf_name, present=False)
    _rm = " ".join(indel_window.quote(d) for d in dict.fromkeys(_stores + list(building)))
    for idx, w, logged in indel_window.mismatched_indexes(library, vcf_name, log_dir):
        # (with the variant index of its name, built with it from one enrichment, which no
        # window tells: removed alone, the INDELS index was built anew and the variant index
        # of the other enrichment searched with no word, W1C-B2R2-2 of the wave 1c-a review)
        _pair = indel_window.with_its_variant_index(idx)
        notes.append(
            f"WARNING [build-index-only]: the INDELS index {idx} was built from fake-indel "
            f"windows of {indel_window.describe(w)} reference bases, and the indel logs of "
            f"{vcf_name} ({log_dir}) record windows of "
            f"{' and '.join(indel_window.describe(x) for x in logged)}: they come from two "
            f"enrichments, and every search of it refuses it. "
            + (f"Remove it and the variant index of its name, {_pair[1]}, built with it from "
               f"the same enrichment, which it holds no window to tell (rm -rf "
               f"{' '.join(indel_window.quote(p) for p in _pair)}), and build them again with "
               f"build-index-only." if len(_pair) > 1 else
               f"Remove it (rm -rf {indel_window.quote(idx)}) and build it again with "
               f"build-index-only."))
    _sites = indel_window.sites_only(workdir, vcf_name, vcf_dir) if widths - {engine} else False
    for w in sorted(widths - {engine}):
        notes.append(
            f"WARNING [build-index-only]: the enrichment of {vcf_name} in place ({enriched}) "
            f"holds fake-indel windows of {w[0]} reference bases before an indel and {w[1]} "
            f"after it (its indel logs, {log_dir}), and the installed CRISPRitz writes "
            f"{engine[0]} and {engine[1]}: a target that holds an indel there holds up to "
            f"{indel_window.reach(w)} bases, guide, PAM and DNA bulges counted"
            + (f" ({indel_window.reach(w, mnv=True)} at a record whose REF and ALT differ at "
               f"their first base)" if indel_window.reach(w, mnv=True) != indel_window.reach(w)
               else "") +
            f", against {indel_window.reach(engine)} on windows of "
            f"{indel_window.describe(engine)}: the indel off-targets of a longer target are in no "
            f"INDELS index built from it. Every search reads each window's width from its log, so "
            f"its rows are right. "
            + (f"For the installed CRISPRitz's windows: "
               f"{indel_window.sites_only_way(vcf_name, workdir, genome_ref)}. "
               + indel_window.kit_removal("that enrichment", vcf_name,
                                          stores=list(dict.fromkeys(_stores + list(building))))
               if _sites else
               f"To enrich {vcf_name} with the installed CRISPRitz's windows, "
               f"remove that enrichment and all that was built from it, as an enrichment of another "
               f"CRISPRitz differs in its SNPs too (2.9.1 enriched only the last ALT of a site "
               f"written on several records) and a search would read stores of the two together: "
               f"its genomes, dictionaries, indel logs and dict-less tiers, and every index of the "
               f"dataset (rm -rf {_rm}; and any copy of those indexes in a library you search with "
               f"--index-path), then run build-index-only again, which enriches the dataset anew "
               f"and builds its index, and its tiers with --samplesID, from that enrichment (a "
               f"build or a search builds each other index of it again where it needs it; of a "
               f"published dataset, its archive and enriched-genome kit of CRISPRme 2.10.0 may be "
               f"installed instead: docs/PRECOMPUTED_INDEXES.md)."))
    return notes


def _write_index_meta(index_dir: str, pamfile: str) -> None:
    """Records what index ``index_dir`` holds (index_fit.write_index_meta) where it has no
    record yet: an index found in place, built before CRISPRme recorded it, or by
    crispritz.py itself, or downloaded. A build records it as it builds (_build_index_dir);
    of one found in place only what it holds itself is recorded. A record that cannot be
    written is said on stdout, and the run goes on."""
    if os.path.isdir(index_dir):
        why = index_fit.write_index_meta(index_dir, pamfile)
        if why:
            print(f"Note: {why}", flush=True)


def _index_to_build(library: str, pam: str, n: int, rest: str, pamfile: str,
                    three_prime: bool) -> str:
    """The index folder of ``library`` that build-index-only builds, or keeps when it is in
    place, for PAM file ``pamfile`` (of PAM ``pam``, on the 3' side of the guide with
    ``three_prime``) with -bMax ``n``, for ``rest`` (the genome, and +<dataset> for a
    variant index).

    Since 2.10.0 an index is built under the name that says its guide length and its side
    (index_fit.index_name: 20-NRR_3_hg38, TTTV-23_3_hg38), as a search builds one: under
    the older name, <PAM>_<N>_<genome>, the indexes of one PAM for the two sides of the
    guide, or for two guide lengths, took one name, and the build of one stopped on the
    other in place. An index of the older name in place -- an earlier release's, or a
    download -- is still kept when nothing it records says it is another index
    (_older_index_differs): its side is then _refuse_other_side_build's to check, as
    before. One that is another is left as it is, saying so, and this one is built beside
    it.
    """
    guide = index_fit.pam_file_spacer(pamfile) or 0
    named = os.path.join(library, index_fit.index_name(pam, n, rest, guide, three_prime))
    older = os.path.join(library, f"{pam}_{n}_{rest}")
    if named == older or os.path.isdir(named) or not os.path.isdir(older):
        return named
    differs = _older_index_differs(older, guide, three_prime)
    if not differs:
        return older
    print(f"{older} is {differs}: it is left as it is, and this index is built beside it, "
          f"as {os.path.basename(named)}.", flush=True)
    return named


def _older_index_differs(index_dir: str, guide: int, three_prime: bool) -> "Optional[str]":
    """What makes ``index_dir``, an index in place under the older name <PAM>_<N>_<genome>,
    another index than the one build-index-only builds for a guide of ``guide`` nt with its
    PAM on the 3' side of the guide (``three_prime``) or the 5' side: it holds no .bin (no
    index), it is in an index format this install does not search (index_fit.
    unreadable_format_error), its .bin files were built for another guide length, or the
    header of its .bin files (index format 2), else its .pam_build, records the other side.
    None when nothing it records says so."""
    try:
        if not any(f.endswith(".bin") for f in os.listdir(index_dir)):
            return "no index (it holds no .bin file)"
    except OSError:
        return None
    if index_fit.unreadable_format_error(index_dir):
        return "an index a newer CRISPRitz built, in an index format this install does not search"
    built = index_fit.built_guide_len(index_dir)
    if built and guide and built != guide:
        return f"an index built for a {built}-nt guide (as its .bin files record)"
    recorded = _recorded_three_prime(index_dir)
    if recorded is not None and recorded != three_prime:
        where = ("the header of its .bin files" if index_fit.built_five_prime(index_dir)
                 is not None else "its .pam_build")
        return (f"an index for a PAM on the {3 if recorded else 5}' side of the guide (as "
                f"{where} records)")
    return None


def _own_index_name(index_dir: str, three_prime: bool, guide: int = 0) -> str:
    """The folder beside it that index ``index_dir`` takes under the name of 2.10.0
    (index_fit.index_name), which records what it is: the guide length its .bin files were
    built for (``guide`` where they record none), and the side of the guide its PAM is on,
    3' with ``three_prime``. ``index_dir`` itself where neither length is known."""
    parsed = index_fit.parse_index_name(index_dir)
    built = index_fit.built_guide_len(index_dir) or guide
    return os.path.join(os.path.dirname(index_dir), index_fit.index_name(
        parsed[0], parsed[1], parsed[2], built, three_prime))


def _rename_advice(index_dir: str, three_prime: bool, guide: int = 0) -> str:
    """``mv '<index_dir>' '<its name of 2.10.0>'`` (_own_index_name) for a message, or "" where
    that name says no more than its own, or another folder has it."""
    own = _own_index_name(index_dir, three_prime, guide)
    if own == index_dir or os.path.lexists(own):
        return ""
    return f"mv '{index_dir}' '{own}'"


def _refuse_other_side_build(index_dir: str, pamfile: str) -> None:
    """Stops build-index-only when ``index_dir``, the index in place it keeps
    (_index_to_build), records the other side of the guide from ``pamfile`` -- in the header
    of its .bin files (index format 2: CRISPRitz 2.10.0 and later), else in its
    ``.pam_build`` -- or no side that tells.

    An index stores its targets on the side where the PAM file it was built from puts the
    PAM. build-index-only keeps an index it finds in place and records ``pamfile`` on it
    (_write_pam_build), so recording a 5' file on a 3' build, or the reverse, would make a
    search on its real side refuse it and one on the other side search it wrong. A name of
    2.10.0 says the side (index_fit.parse_index_name), and a search reads it ahead of the
    header and the .pam_build: one whose header or .pam_build records the other side was
    named (or recorded, by its .pam_build) for the wrong one. Under the older name, which
    says none, an index of format 1 with no usable .pam_build records no side to
    contradict, and is recorded as before -- but for an all-N one of a width but 3 and 8
    (the published ones, 3' builds), which a search before 2.8.1 built from a 5' PAM file
    as well as from a 3' one: a 3' file is not recorded on it (a 5' one is, as 2.8.1 says
    to do). One of the older name that records the other side is kept only when
    ``pamfile`` says no guide length, as its own index then takes that name
    (_index_to_build builds one beside it otherwise). Each refusal says how to name the
    index in place for what it is (_rename_advice): its side, and the guide length its
    .bin files record, which records it and takes it out of the way.
    """
    parsed = index_fit.parse_index_name(index_dir)
    if not parsed or not os.path.isdir(index_dir):
        return
    try:
        with open(pamfile) as fh:
            wanted = int(fh.readline().split()[-1])
    except (OSError, ValueError, IndexError):
        return
    if not wanted:
        return
    guide = index_fit.pam_file_spacer(pamfile) or 0
    side = {True: "3'", False: "5'"}
    recorded = _recorded_three_prime(index_dir)
    # where that is recorded: the header of its .bin files (index format 2), else .pam_build
    where = ("the header of its .bin files" if index_fit.built_five_prime(index_dir) is not None
             else "its .pam_build")
    named = {3: True, 5: False}.get(parsed[4])  # the side its name says (since 2.10.0)
    what = "a PAM-less index" if set(parsed[0]) == {"N"} else "an index"
    if named is not None:  # (of this side: _index_to_build names it so)
        if recorded is not None and recorded != named:
            mv = _rename_advice(index_dir, recorded, guide)
            error(
                f"{index_dir} is already there, and {where} records a PAM on the "
                f"{side[recorded]} side of the guide, which its name does not: it was named"
                + (", or recorded," if where == "its .pam_build" else "")
                + f" for the wrong side. If it was built for the {side[recorded]} "
                f"side, name it so" + (f" ({mv})" if mv else "")
                + (f"; if not, remove its record (rm '{index_dir}/.pam_build')"
                   if where == "its .pam_build" else "")
                + ". Then run this again."
            )
        return
    if recorded is None:
        if set(parsed[0]) == {"N"} and len(parsed[0]) not in (3, 8) and wanted > 0:
            mv3, mv5 = (_rename_advice(index_dir, True, guide),
                        _rename_advice(index_dir, False, guide))
            error(
                f"{index_dir} is already there, a PAM-less index that records no side of the "
                f"guide (.pam_build): a search before 2.8.1 built one of that width from a 5' "
                f"PAM file as well as from a 3' one, so {pamfile}, a 3' PAM file, is not "
                f"recorded on it. Name it for the side of the PAM file it was built from, "
                f"which records it: for a 3' one" + (f" ({mv3})" if mv3 else "") + ", this run "
                f"then keeps it; for a 5' one" + (f" ({mv5}, or run this with that file)" if mv5
                                                 else " (run this with that file)")
                + ", this run then builds its own beside it."
            )
        return
    if recorded != (wanted > 0):
        mv = _rename_advice(index_dir, recorded, guide)
        error(
            f"{index_dir} is already there, {what} for a PAM on the {side[recorded]} side of "
            f"the guide (as {where} records), and {pamfile} puts the PAM on the "
            f"{side[wanted > 0]} side. {os.path.basename(pamfile)} says no guide length, so "
            f"the index for it takes the same name: "
            + (f"name this one for what it is ({mv}), which records it, or " if mv else "")
            + "build it in another working directory (--path)."
        )


def _refuse_unreadable_build(index_dir: str) -> None:
    """Stops build-index-only when ``index_dir`` is an index in place in an index format this
    install does not search (index_fit.unreadable_format_error: built by a newer CRISPRitz
    than this CRISPRme, or than the installed CRISPRitz, reads): every search refuses it, so
    it is not kept as "already present". Never removed here."""
    newer = index_fit.unreadable_format_error(index_dir) if os.path.isdir(index_dir) else None
    if newer:
        error(newer + ".")


def _refuse_short_build(index_dir: str, pamfile: str, bdna: int, brna: int) -> None:
    """Stops build-index-only when ``index_dir`` is an index already in place, built for
    a guide too short for ``pamfile`` at these bulges (index_fit; its .bin files record
    the length). build-index-only keeps an index it finds in place and, before this check,
    said "already present" and recorded ``pamfile`` on it (_write_pam_build), which left a
    record that contradicts the index and a search of it that reports wrong alignments.
    Since 2.10.0 it builds under a name that says the guide length (_index_to_build), and
    keeps one of the older name built for another length beside it, so the one in the
    way is under that name, built for another guide than its name says: named for that
    one (_rename_advice), it is out of the way. Never removed here. Nor is one in an index
    format this install does not search kept (_refuse_unreadable_build).
    """
    _refuse_unreadable_build(index_dir)
    built = index_fit.built_guide_len(index_dir)
    guide = index_fit.pam_file_spacer(pamfile)
    n = int(os.path.basename(index_dir).split("_")[1])
    if not index_fit.fits(built, n, guide, bdna, brna):
        parsed = index_fit.parse_index_name(index_dir)
        # (its side as its name says it, or its .pam_build; 3' as a search takes it, else)
        three_prime = (parsed[4] == 3) if parsed[4] else (_recorded_three_prime(index_dir)
                                                          is not False)
        mv = _rename_advice(index_dir, three_prime)
        error(
            f"{index_dir} is already there, built for a {built}-nt guide (as its .bin files "
            f"record), and {pamfile} asks for a {guide}-nt guide with {bdna} DNA and {brna} "
            f"RNA bulge(s): it stores too few bases per site, so a search of it would report "
            f"wrong alignments and lose off-targets. "
            + (f"Its name says a {parsed[3]}-nt guide: " if parsed[3] else
               "The index for that PAM file has the same name: ")
            + (f"name it for the guide it was built for ({mv}), and run this again, which "
               f"builds this one under its own name; or move it out of "
               f"{os.path.dirname(index_dir)}." if mv else
               f"build it in another working directory (--path), or move this one out of "
               f"{os.path.dirname(index_dir)}.")
        )


def _check_genome_layout(genomedir: str) -> None:
    """Stops build-index-only, with an ERROR that says what to do, on a genome
    folder it cannot index as a search reads it: one FASTA file a sequence, named
    after it, at the top of the folder (genome_layout.py). index-genome indexes the
    ``*.fa`` files there only, so a folder that holds none (a UCSC chromFa archive
    unpacked with its chroms/ folder, FASTAs named .fasta or still gzipped) gave an
    index with no .bin, which every search refuses, and a file of several sequences
    one that the search refuses to use. A file of one sequence named otherwise gave
    an index of the sequence, but every search of the folder dropped all its
    off-targets: a search takes each file for the sequence it is named after. A header
    that is more than >id, or CR line ends, gave an index named after the whole line,
    and every search of it lost results, often all of them with no error. A CR is
    looked for in the whole of each file, which the build reads anyway: lines that end
    in CR past the first ones (which a search's check, two lines a file, does not
    read) built, with thousands of warnings on stderr, and every search of that index
    found nothing. A CR that only ends a file counts too: with a PAM in the last bases
    of the sequence, the build warned on stderr and a search of the index (or of the
    variant one, as the enricher keeps every CR) crashed or reported other rows
    (genome_layout._unclean_reason)."""
    from genome_layout import (describe_header_problems, describe_problem,
                               find_multi_record_fastas, find_name_mismatched_fastas)

    names = sorted(os.listdir(genomedir))
    if not any(n.split(".")[-1] == "fa" and os.path.isfile(os.path.join(genomedir, n))
               for n in names):
        found = sorted(
            os.path.relpath(os.path.join(top, f), genomedir)
            for top, _dirs, files in os.walk(genomedir)
            for f in files if f.endswith((".fa", ".fasta", ".fa.gz", ".fasta.gz"))
        )
        shown = ", ".join(found[:3]) + (", ..." if len(found) > 3 else "")
        error(
            f"The genome folder {genomedir} holds no .fa file at its top, so there is "
            f"nothing to index"
            + (f" (it holds {shown})" if found else "")
            + ". CRISPRme needs one decompressed FASTA file per sequence there, named "
            "after it (chr1.fa, chr2.fa, ...): move the .fa files up out of their "
            "folder, rename .fasta to .fa, or gunzip them, then run build-index-only "
            "again. (A genome uploaded from the web Settings page is laid out this "
            "way: remove this one there, with the indexes built on it, and upload it "
            "again.)"
        )
    multi = find_multi_record_fastas(genomedir)
    if multi:
        fname, ids = next(iter(multi.items()))
        # an index built from the folder as it is gives the sites of every sequence of
        # the file under the name of its first, and every later search and build would
        # take it as it is
        genome = os.path.basename(os.path.normpath(genomedir))
        error(
            describe_problem(genomedir, fname, ids)
            + "\nThen remove each index built from the folder while it held that file "
            f"(genome_library/*_{genome}, genome_library/*_{genome}+*, and the variant "
            f"genomes Genomes/{genome}+*), which gives every sequence's sites under the "
            "name of its first, and run build-index-only again. (A genome uploaded from "
            "the web Settings page is split this way: remove this one there, with the "
            "indexes built on it, and upload it again.)"
        )
    # (before the next: its --split fixes a file that also has the wrong name, its mv not;
    # deep: a CR anywhere in a file, not in its first two lines only)
    for _problem in describe_header_problems(genomedir, deep=True):
        error(_problem)
    # one sequence, in a file not named after it (an upload of hg38_chr22.fa holding
    # >chr22, or of a bacterial genome, was installed so): the search found its
    # off-targets and dropped them all, its chromosome list being the file names. An
    # index built from it is named after the sequence, and stays good once renamed.
    misnamed = [(f, rid) for f, rid in find_name_mismatched_fastas(genomedir).items()
                if f.split(".")[-1] == "fa"]
    if misnamed:
        (fname, rid), more = misnamed[0], len(misnamed) - 1
        path = os.path.join(genomedir, fname)
        error(
            f"{path} holds the sequence {rid}, but a search takes each FASTA file for "
            f"the sequence it is named after ({fname.rsplit('.', 1)[0]}), so every search "
            f"of this folder finds the off-targets of {rid} and then drops them all"
            + (f" ({more} more file(s) here are named so)" if more else "")
            + f". Name each file after its sequence (mv '{path}' "
            f"'{os.path.join(genomedir, rid + '.fa')}', or python "
            f"PostProcess/genome_layout.py --split {genomedir}, which renames them all), "
            "then run build-index-only again. (A genome uploaded from the web Settings "
            "page is named this way: remove this one there, with the indexes built on "
            "it, and upload it again.)"
        )


def _refuse_vcf_of_no_fasta(vcfdir: str, genomedir: str) -> None:
    """Stops a build whose enrichment would fail on a VCF file of a chromosome the genome
    has no FASTA file of. crispritz add-variants takes each file's chromosome from the last
    part of its name that holds 'chr' (walk.chr1.vcf.gz: chr1) and reads
    <genome>/<chromosome>.fa: a file named otherwise (nochr.vcf.gz), or a dataset of
    another genome, ended in 'ERROR: cannot open <genome>/<name>.fa' and 'Genome
    enrichment (add-variants) failed' (wset N2; FV :328 from the web)."""
    if not os.path.isdir(vcfdir):
        return
    for name in sorted(os.listdir(vcfdir)):
        if not name.endswith(".vcf.gz"):
            continue
        chrom = ([tok for tok in name.split(".") if "chr" in tok] or [""])[-1]
        if chrom and not os.path.isfile(os.path.join(genomedir, f"{chrom}.fa")):
            error(
                f"The VCF dataset cannot be enriched: the name of {name} makes it a VCF of "
                f"chromosome {chrom} (the enrichment, crispritz add-variants, takes the last "
                f"part of a VCF's file name that holds 'chr' for its chromosome), and the "
                f"genome {genomedir} has no {chrom}.fa. Name each VCF after the chromosome "
                f"it holds (<name>.chr<N>.vcf.gz), as the genome's FASTA file of it is "
                f"named, or build the index with the genome the dataset is of"
            )


class _NoChrInName(Exception):
    """A VCF to split holds a chromosome whose name the enrichment cannot read
    (_ensure_per_chromosome_vcfs)."""


def _ensure_per_chromosome_vcfs(vcfdir: str) -> None:
    """Make a variant dataset usable by ``crispritz add-variants``, which requires
    the VCF folder to hold **per-chromosome** files and derives each chromosome from
    a ``.chr<N>.`` token in the filename. A user who registers a single multi-
    chromosome VCF (the natural input) would otherwise hit a cryptic empty-chromosome
    enrichment crash (``Genomes/<g>/.fa``). So, in place, transparently split any VCF
    that isn't already named per-chromosome into ``<base>.<chrom>.vcf.gz`` (bgzip +
    tabix). A no-op when the folder is already per-chromosome (the shipped datasets),
    so it is safe to call on every variant build.

    The split reads each file by region, through its index: one with no .tbi or .csi
    beside it (the web Settings uploader takes one file at a time) is indexed first,
    in a scratch folder, so the user's folder is never written to; a plain-gzip one,
    which tabix cannot index, is recompressed with bgzip there first. What the tools
    print goes to stdout, or into the error when one fails: to a pipeline that runs
    build-index-only, any output on stderr fails the run.
    """
    import tempfile

    if not os.path.isdir(vcfdir):
        return
    vcfs = [f for f in os.listdir(vcfdir) if f.endswith(".vcf.gz")]
    if not vcfs:
        return  # nothing to normalize (dicts-only / empty dataset)
    # Already per-chromosome? crispritz needs a '.chr<N>.' token in EVERY filename.
    if all(any("chr" in tok for tok in f.split(".")) for f in vcfs):
        return
    bcftools = shutil.which("bcftools")
    tabix = shutil.which("tabix")
    if not bcftools or not tabix:
        error(
            "The VCF dataset is a single multi-chromosome file and must be split "
            "per chromosome for enrichment, but bcftools/tabix were not found to do "
            "it automatically. Provide per-chromosome '<name>.chr<N>.vcf.gz' files."
        )

    def _run(cmd):
        done = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        said = done.stderr.decode(errors="replace").strip()
        if done.returncode != 0:
            raise RuntimeError(
                f"{os.path.basename(cmd[0])} {' '.join(cmd[1:])} failed: "
                f"{said or f'exit status {done.returncode}'}"
            )
        if said:
            print(said, flush=True)
        return done.stdout.decode(errors="replace")

    def _bgzf(path):
        # a gzip member with the BGZF extra field (the SAM/BAM spec's BC subfield)
        with open(path, "rb") as fh:
            head = fh.read(18)
        return head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"

    realdir = os.path.realpath(vcfdir)
    tmp = tempfile.mkdtemp(prefix=".vcfsplit_", dir=os.path.dirname(os.path.abspath(vcfdir)))
    # (inside tmp, so that a run killed meanwhile leaves no other folder than tmp)
    work = os.path.join(tmp, ".index")
    try:
        for f in vcfs:
            src = os.path.join(realdir, f)
            base = f[: -len(".vcf.gz")]
            if not (os.path.isfile(src + ".tbi") or os.path.isfile(src + ".csi")):
                # tabix writes an index beside the name it is given: a link to the
                # file, or the bgzip copy of a plain-gzip one
                os.makedirs(work, exist_ok=True)
                indexed = os.path.join(work, f)
                if _bgzf(src):
                    os.symlink(src, indexed)
                else:
                    _run([bcftools, "view", src, "-Oz", "-o", indexed])
                _run([tabix, "-p", "vcf", indexed])
                src = indexed
            chroms = _run([tabix, "-l", src]).split()
            # The enrichment takes each file's chromosome from the token of its name that
            # holds 'chr' and reads Genomes/<genome>/<that token>.fa: a chromosome named
            # without it (1, Contig1, NC_000913.3) was split under its own name, and the
            # build failed on 'cannot open .../.fa' (wset N2)
            unnamed = [chrom for chrom in chroms if "chr" not in chrom]
            if unnamed:
                raise _NoChrInName(
                    f"{f} holds the chromosome(s) {', '.join(unnamed[:5])}"
                    f"{' ...' if len(unnamed) > 5 else ''}, whose names do not hold 'chr': "
                    f"the enrichment (crispritz add-variants) takes a VCF's chromosome from "
                    f"the part of its file name that holds 'chr' (<name>.chr<N>.vcf.gz) and "
                    f"reads the genome's FASTA file of that name. Rename them in the VCF to "
                    f"the names of the genome's sequences (bcftools annotate --rename-chrs "
                    f"<old new file>, e.g. 1 to chr1), sequences named with 'chr' too, then "
                    f"add it again")
            for chrom in chroms:
                dst = os.path.join(tmp, f"{base}.{chrom}.vcf.gz")
                _run([bcftools, "view", "-r", chrom, src, "-Oz", "-o", dst])
                _run([tabix, "-p", "vcf", dst])
    except _NoChrInName as exc:
        shutil.rmtree(tmp, ignore_errors=True)
        error(f"The VCF dataset cannot be enriched: {exc}")
    except Exception as exc:  # noqa: BLE001
        shutil.rmtree(tmp, ignore_errors=True)
        hint = (". Sort it by position (bcftools sort -Oz -o <sorted>.vcf.gz <file>), "
                "then add it again" if "nsorted positions" in str(exc) else "")
        error(f"Auto-splitting the VCF dataset into per-chromosome files failed: {exc}{hint}")
    shutil.rmtree(work, ignore_errors=True)
    # mkdtemp makes a folder only its owner can enter: give it the mode any other
    # folder made here gets (the umask's), as the uploaded dataset folder it replaces
    umask = os.umask(0)
    os.umask(umask)
    os.chmod(tmp, (os.stat(tmp).st_mode & 0o7000) | (0o777 & ~umask))
    # Replace the registered folder (a symlink to the user's data, or a real dir)
    # with the normalized per-chromosome dir, atomically. The user's original files
    # are untouched (we only ever read them).
    if os.path.islink(vcfdir):
        os.unlink(vcfdir)
    elif os.path.isdir(vcfdir):
        shutil.rmtree(vcfdir)
    os.rename(tmp, vcfdir)
    print(
        "Auto-split the VCF dataset into per-chromosome files for enrichment.",
        flush=True,
    )


def _build_index_vcfdir(args: List[str], workdir: str) -> str:
    """Returns the VCF dataset directory build-index-only's --vcf names.

    --vcf accepts EITHER a VCF dataset directory (build-index-only's original form)
    OR a config file listing VCF folder names under VCFs/ (the SAME form
    complete-search uses), so the two subcommands take --vcf consistently. A
    directory is used as-is; a listing file must name exactly ONE dataset folder
    (build-index-only builds a single dataset's index -- combined panels are made
    by merging the source VCFs first, then building the merged folder).
    """
    _vcf_arg = os.path.abspath(args[args.index("--vcf") + 1])
    if os.path.isdir(_vcf_arg):
        vcfdir = _vcf_arg
    elif os.path.isfile(_vcf_arg):
        with open(_vcf_arg) as _vf:
            _folders = [ln.strip() for ln in _vf if ln.strip() and not ln.startswith("#")]
        if not _folders:
            error(f"The --vcf config file {_vcf_arg} is empty (expected one VCF folder name)")
        if len(_folders) > 1:
            error(
                "build-index-only builds ONE dataset's index, but the --vcf config file "
                f"lists {len(_folders)} folders ({', '.join(_folders)}). Build each "
                "separately, or merge the source VCFs into one folder first for a combined panel."
            )
        vcfdir = os.path.abspath(os.path.join(workdir, "VCFs", _folders[0]))
        if not os.path.isdir(vcfdir):
            error(f"VCF folder '{_folders[0]}' from {_vcf_arg} not found under {workdir}/VCFs/")
    else:
        error(
            f"--vcf must be a VCF dataset directory or a config file listing VCF folder "
            f"names under VCFs/ (got {_vcf_arg}, which is neither)"
        )
    return vcfdir


def _refuse_locked_build(output: str, *guarded: str) -> None:
    """Stops build-index-only while a search holds the build lock of ``output``.

    complete-search holds ``<output>.lock`` while it enriches a genome or builds an
    index: a directory whose ``owner`` record has host=, pid= and started= lines
    (CRISPRme 2.8.0 writes none). What the lock guards -- ``output``, and the
    ``guarded`` paths with it -- is unfinished meanwhile, and stays so after that
    run dies, until a search takes the lock over and builds it again. So it is
    neither used as present nor built here: the run ends with an ERROR on stderr
    that names the lock, its owner and what to do, and exit status 1.
    """
    lock = output + ".lock"
    if not os.path.isdir(lock):
        return
    owner = {}
    try:
        with open(os.path.join(lock, "owner")) as fh:
            for line in fh:
                key, _, value = line.rstrip("\n").partition("=")
                owner.setdefault(key, value)
    except OSError:
        pass
    # (not "run complete-search", which takes a dead run's lock over: an enrichment it
    # makes has no SNP codes on its fake-indel genome, nor an INDELS index built from it)
    clear = "".join(f" '{p}'" for p in (lock, output) + guarded)
    if owner.get("pid"):
        error(
            f"{output} is locked by the run that builds it: {lock} is held by pid "
            f"{owner['pid']} on {owner.get('host', '?')} (a run started "
            f"{owner.get('started', '?')}). Wait for that run to finish, then run "
            f"build-index-only again. If no run is building it, remove the lock and "
            f"what it guards, then run build-index-only again: rm -rf{clear}"
        )
    error(
        f"{output} is locked by the run that builds it: {lock} has no owner record "
        f"(CRISPRme 2.8.0 writes none, and complete-search never takes such a lock "
        f"over). Wait for that run to finish, then run build-index-only again. If no "
        f"run is building it, remove the lock and what it guards, then run "
        f"build-index-only again: rm -rf{clear}"
    )


class _BuildSignal(BaseException):
    """A SIGTERM or SIGHUP that ends a build (see _in_build_dir)."""


def _raise_build_signal(signum, frame):
    raise _BuildSignal(signum)


def _proc_stat(pid) -> Tuple[str, str]:
    """The state of process ``pid`` -- R, S, D...; T stopped, t traced, Z exited but
    not reaped -- and its start time: fields 3 and 22 of /proc/<pid>/stat, as the
    search's _lock_state reads them (submit_job_automated_new_multiple_vcfs.sh). Two
    empty strings where /proc cannot tell: no such process, one hidden from this run
    (hidepid), no /proc, or a /proc that is not this PID namespace's (it shows this
    run under another PID)."""
    try:
        with open("/proc/self/stat") as fh:
            if fh.read().split(" ", 1)[0] != str(os.getpid()):
                return "", ""
        with open(f"/proc/{pid}/stat") as fh:
            # the fields follow the last ") ", as the name before it may hold either
            fields = fh.read().rpartition(") ")[2].split()
    except OSError:
        return "", ""
    return (fields[0], fields[19]) if len(fields) > 19 else ("", "")


_build_owner = {}  # this run's owner record (_build_dir_owner)


def _build_dir_owner() -> dict:
    """This run's owner record, which every build directory it makes holds
    (_in_build_dir): the host, PID namespace, PID and start time that a search's
    build lock records, with the same keys (_lock_me in
    submit_job_automated_new_multiple_vcfs.sh)."""
    import time

    if not _build_owner:
        try:
            pidns = os.readlink("/proc/self/ns/pid")
        except OSError:
            pidns = ""
        _build_owner.update(
            host=os.uname().nodename,
            pidns=pidns,
            pid=str(os.getpid()),
            started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        )
        pstart = _proc_stat(os.getpid())[1]
        if pstart:
            _build_owner["pstart"] = pstart
    return _build_owner


def _build_dir_gone(path: str) -> Tuple["bool | None", dict]:
    """Whether the owner of build directory ``path`` is gone, and its owner record.
    True when the record names this host and PID namespace and that PID is no longer
    running, is a zombie (a run that died unreaped) or is another process's by now
    (one that started at another time than the record says). None when the record
    names another host or PID namespace, where the PID cannot be checked. Else
    False: the owner is running or stopped (Ctrl-Z, a SLURM suspend), or is a
    process this run may not signal, or there is no record. These are the rules of
    the search's _lock_stale, but for its 15-minute refresh, which a build directory
    does not have."""
    record = {}
    try:
        with open(os.path.join(path, "owner")) as fh:
            for line in fh:
                key, sep, value = line.rstrip("\n").partition("=")
                if sep:
                    record.setdefault(key, value)
    except OSError:
        return False, record
    me = _build_dir_owner()
    if not record or record == me:
        return False, record
    if record.get("host") != me["host"] or record.get("pidns") != me["pidns"]:
        return None, record
    pid = record.get("pid", "")
    if not pid.isdigit() or not 0 < int(pid) < 1 << 31:
        return False, record
    if pid != me["pid"]:  # (this run's own PID in a record it did not write: a dead run's, reused)
        state, pstart = _proc_stat(pid)
        if state and record.get("pstart") and pstart != record["pstart"]:
            return True, record  # not that run, but its PID reused
        if state:
            return state in ("Z", "X"), record
        # where /proc cannot tell: only "No such process" means gone
        try:
            os.kill(int(pid), 0)
        except ProcessLookupError:
            return True, record
        except OSError:  # a process this run may not signal (another user's)
            return False, record
        return False, record
    return True, record


def _remove_build_dir(path: str) -> None:
    """Removes build directory ``path``, its owner record last: a run ended while it
    removes the directory, or an engine still writing into it, leaves the record,
    and with it the directory for a later build to reclaim (_reclaim_build_dirs)."""
    try:
        names = os.listdir(path)
    except OSError:
        return
    for name in names:
        entry = os.path.join(path, name)
        if name == "owner":
            continue
        if os.path.isdir(entry) and not os.path.islink(entry):
            shutil.rmtree(entry, ignore_errors=True)
        else:
            try:
                os.remove(entry)
            except OSError:
                pass
    try:
        if os.listdir(path) == ["owner"]:
            os.remove(os.path.join(path, "owner"))
        os.rmdir(path)
    except OSError:
        pass


_build_dirs_left = set()  # the ones _reclaim_build_dirs has said it leaves


def _reclaim_build_dirs(parent: str, prefix: str) -> None:
    """Removes the build directories ``<parent>/<prefix>*`` whose owner is gone
    (_build_dir_gone), with a line on stdout for each. A run SIGKILLed (an OOM kill,
    a container stop) leaves its build directory, holding a partial index or
    enrichment that nothing else ever reclaims: as large as the index or enriched
    genome itself, and hidden. One whose owner cannot be checked from here is left,
    with a line on stdout (once a run) that says how to remove it once that run is
    gone."""
    try:
        names = sorted(os.listdir(parent))
    except OSError:
        return
    for name in names:
        path = os.path.join(parent, name)
        if not name.startswith(prefix) or os.path.islink(path) or not os.path.isdir(path):
            continue
        gone, record = _build_dir_gone(path)
        owner = (
            f"the build-index-only run that made it (pid {record.get('pid')} on "
            f"{record.get('host')}, started {record.get('started', '?')})"
        )
        if gone:
            print(f"Removing {path}: {owner} is gone.", flush=True)
            _remove_build_dir(path)
        elif gone is None and path not in _build_dirs_left:
            _build_dirs_left.add(path)
            print(
                f"Leaving {path}: {owner} ran in another PID namespace (another "
                f"container, or this one before a restart) or on another host, so this "
                f"run cannot tell whether it still runs. If it does not, remove it: "
                f"rm -rf '{path}'",
                flush=True,
            )


def _mark_unfinished(directory: str) -> None:
    """Marks ``directory`` as being written in place by this run: a hidden
    ``<directory>/.building`` that holds this run's owner record (_build_dir_owner).
    A step that writes its output into place file by file -- the dict-less tiers,
    the indel genotype store, the SNP overlay of a fake-indel genome in place, an
    enrichment going into place -- sets it before it starts and takes it away once
    it has ended
    (_unmark_unfinished): a part that a stop leaves looks like a whole one, and
    complete-search refuses it while the mark is there (_refuse_unfinished). It
    makes ``directory`` if need be."""
    marker = os.path.join(directory, ".building")
    try:
        os.makedirs(marker, exist_ok=True)
        # through a rename, as a build directory's record (_in_build_dir)
        record = os.path.join(marker, f"owner.{os.getpid()}")
        with open(record, "w") as fh:
            fh.write("".join(f"{k}={v}\n" for k, v in _build_dir_owner().items()))
        os.replace(record, os.path.join(marker, "owner"))
    except OSError as exc:
        error(f"Cannot mark {directory} as being written ({exc})")


def _unmark_unfinished(directory: str, made: bool = False) -> None:
    """Takes away the mark of _mark_unfinished, its owner record last; with ``made``
    (``directory`` was made for the mark), ``directory`` too if nothing else is in
    it."""
    _remove_build_dir(os.path.join(directory, ".building"))
    if made:
        try:
            os.rmdir(directory)
        except OSError:
            pass


def _refuse_unfinished(directory: str, what: str, rerun: str) -> None:
    """Ends complete-search with an ERROR while ``directory`` holds the mark of a
    build-index-only run that writes ``what`` there in place (_mark_unfinished): a
    search would take the part written so far for the whole of it, with no error.
    ``rerun`` says what to do once that run has stopped."""
    marker = os.path.join(directory, ".building")
    if not os.path.isdir(marker):
        return
    gone, record = _build_dir_gone(marker)
    who = (
        f" (pid {record.get('pid', '?')} on {record.get('host', '?')}, started "
        f"{record.get('started', '?')})" if record else ""
    )
    if gone or not record:
        error(
            f"{directory} is unfinished: the build-index-only run that wrote {what} "
            f"there{who} stopped before it was done, and a search would use what is "
            f"there as if it were whole. {rerun}, then run this search again."
        )
    if gone is None:
        error(
            f"{directory} is being written, or was left unfinished: the build-index-only "
            f"run that writes {what} there{who} ran in another PID namespace (another "
            f"container, or this one before a restart) or on another host, so this run "
            f"cannot tell whether it still runs. Wait for it to finish, then run this "
            f"search again. If it no longer runs: {rerun}, then run this search again."
        )
    error(
        f"{directory} is being written: a build-index-only run{who} is writing {what} "
        f"there, and a search would use the part written so far as if it were whole. "
        f"Wait for that run to finish, then run this search again."
    )


def _end_cleanly(cleanup, handlers: dict) -> None:
    """Calls ``cleanup()`` and puts the signal handlers in ``handlers`` back, then
    ends the run by the first SIGINT, SIGTERM or SIGHUP that came meanwhile: until
    then a handler only notes it, so that a second Ctrl-C cannot cut the cleanup
    short. (A signal mask cannot hold it back: it does so for the thread that sets
    it only, and the kernel then gives the signal to another thread -- numpy's
    OpenBLAS starts them at import -- while its Python handler still runs in the
    main thread.) The enrichment's last renames are held back the same way."""
    import signal

    came = []
    # the handler each one gets back: the one from before _with_cleanup, else its own.
    # SIGINT's goes back last: from then on a Ctrl-C raises KeyboardInterrupt.
    back = {sig: handlers.get(sig, signal.getsignal(sig))
            for sig in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT)}
    try:
        for sig, handler in back.items():
            if handler not in (signal.SIG_IGN, None):  # (one ignored, as under nohup, stays so)
                signal.signal(sig, lambda signum, frame: came.append(signum))
        cleanup()
    finally:
        for sig, handler in back.items():
            if handler is not None:
                signal.signal(sig, handler)
    if came:
        os.kill(os.getpid(), came[0])
        sys.exit(128 + came[0])  # (as PID 1, whom a signal's default action spares)


def _with_cleanup(run, cleanup):
    """Returns ``run()``, and calls ``cleanup()`` on every way out but SIGKILL:
    success, failure, an exception, Ctrl-C (and docker stop: the image's STOPSIGNAL), SIGTERM
    (scancel, a container run with another stop signal) and
    SIGHUP. Those two are handled for that while ``run`` runs only, and the run
    still ends by the signal; one this run ignores (nohup) stays ignored. A signal
    that comes during the cleanup waits for its end, then ends the run
    (_end_cleanly)."""
    import signal

    handlers = {}
    try:
        try:
            # SIGTERM and SIGHUP would end the run at once, with no cleanup: raise
            # instead, for the cleanup below
            for sig in (signal.SIGTERM, signal.SIGHUP):
                if signal.getsignal(sig) == signal.SIG_DFL:
                    handlers[sig] = signal.signal(sig, _raise_build_signal)
            return run()
        finally:
            _end_cleanly(cleanup, handlers)
    except KeyboardInterrupt:
        # A Ctrl-C that came just as run ended, before the cleanup held signals back,
        # can have cut it short too: finish it, then end the run by that Ctrl-C
        _end_cleanly(cleanup, handlers)
        raise
    except _BuildSignal as stop:
        # A signal that came just as run ended can have cut that cleanup short, with
        # its handler still in place, which os.kill would raise into again
        signal.signal(stop.args[0], signal.SIG_DFL)
        _end_cleanly(cleanup, handlers)
        # end the run by that signal, as it did before
        os.kill(os.getpid(), stop.args[0])
        sys.exit(128 + stop.args[0])


def _worker_ends_with_run(run: int) -> None:
    """Starts a worker of _in_forked_workers. A worker waits for its next job on a queue
    whose other end it holds too, as a fork inherits it, so it would wait for good once
    the run that forked it was killed: it looks for the run every few seconds."""
    import threading
    import time

    def _watch():
        while os.getppid() == run:
            time.sleep(5)
        os._exit(1)

    threading.Thread(target=_watch, daemon=True).start()


def _in_forked_workers(function, jobs, workers: int) -> list:
    """Returns ``[function(*job) for job in jobs]``, at most ``workers`` of them at a
    time, each in a forked process. A worker that dies, as one the OOM killer picks does,
    raises BrokenProcessPool here. A multiprocessing.Pool sees no such thing: it starts an
    idle worker in its place and waits for the result for good, so the run, and the web
    Settings job it is, never ended. What a job raises is raised here too. Either way, or
    on a Ctrl-C, no other job starts and the workers are stopped, as a Pool's exit stops
    them (what they leave counts for nothing: each output's last, atomic write says it is
    whole)."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    if not jobs:
        return []
    pool = ProcessPoolExecutor(max_workers=workers,
                               mp_context=multiprocessing.get_context("fork"),
                               initializer=_worker_ends_with_run, initargs=(os.getpid(),))
    try:
        return list(pool.map(function, *zip(*jobs)))
    except BaseException:
        for worker in multiprocessing.active_children():
            worker.terminate()
        raise
    finally:
        pool.shutdown(cancel_futures=True)


def _in_build_dir(parent: str, prefix: str, build, stage=None):
    """Returns ``build(tmp)``, called with ``tmp`` a fresh hidden directory
    ``<parent>/<prefix>*`` to build in, under a name no index or genome listing
    matches. It holds this run's owner record (_build_dir_owner), and is removed on
    every way out but SIGKILL (_with_cleanup). The directories that SIGKILLed runs
    left are removed first (_reclaim_build_dirs). With ``stage``, a ``(parent,
    prefix)`` pair, ``build`` gets a second argument: a function that makes one more
    such directory there, held and removed the same way, for a build that puts
    outputs in place on another file system or mount too (the enrichment's
    dictionaries, in Dictionaries/)."""
    import tempfile

    places = [(parent, prefix)] + ([stage] if stage else [])
    for where, start in places:
        _reclaim_build_dirs(where, start)
    made = []

    def make(where, start):
        try:
            made.append(tempfile.mkdtemp(prefix=start, dir=where))
            # through a rename, so a run reading the record meanwhile sees none or all
            # of it -- never a torn PID it would find dead
            record = os.path.join(made[-1], f"owner.{os.getpid()}")
            with open(record, "w") as fh:
                fh.write("".join(f"{k}={v}\n" for k, v in _build_dir_owner().items()))
            os.replace(record, os.path.join(made[-1], "owner"))
        except OSError as exc:
            error(f"Cannot make a build directory in {where} ({exc})")
        return made[-1]

    def run():
        tmp = make(parent, prefix)
        return build(tmp, lambda: make(*stage)) if stage else build(tmp)

    def cleanup():
        for tmp in made:
            _remove_build_dir(tmp)

    return _with_cleanup(run, cleanup)


def _build_index_dir(cmd, workdir: str, name: str, failure: str, indexed=None,
                     need_bin=False, engine_name=None, indel_logs=None, **kwargs) -> bool:
    """Runs index command ``cmd``, which writes ``./genome_library/<engine_name>`` under
    its working directory (``name`` by default), and puts that in
    ``<workdir>/genome_library/<name>`` only once the command has succeeded. The engine
    names an index <PAM>_<N>_<name>, and an index is named since 2.10.0 in the form that
    says the guide length and the side too (_index_to_build): it is renamed into place.

    Every later run takes an index directory that is there for a finished one, so
    a build that ends early -- Ctrl-C, an OOM kill, a container stop, an engine
    error -- must leave none. The command therefore runs in a hidden build
    directory of genome_library itself (_in_build_dir), and its index is renamed
    into place. A rename within one directory never crosses a file system or a
    mount point (genome_library may be a bind mount of its own), and the index
    takes genome_library's setgid group and default ACL, as one built in place
    does. Every path ``cmd`` names is absolute, so it resolves from there.
    ``failure`` is the error for a command that fails, or that exits 0 but leaves a
    .bin that is not whole (crispritz_bins: buildTST up to CRISPRitz 2.9.1 does not
    check its writes, so a full disk leaves one empty or cut short), or one in an index
    format this install does not search (index_fit.unreadable_bin). buildTST does not
    check that a .bin opened either: with the disk's inode table or a file-count quota
    full, it writes none for the contigs left, or for the parts left of a contig it
    writes in several, and still exits 0. So the run fails the same way when a contig
    that holds a target has no .bin, or lacks a part (crispritz_bins.missing_bins, by the
    rule of the index format the engine wrote: a folder with no .bin, by that of the
    format the installed engine writes), and,
    where such a contig is one missing_bins cannot read as buildTST does, when a
    directory of the index cannot take a file more once the command has ended:
    ``indexed`` is ``(pam_file, max_bulges, [(genome_dir, subdir)...])``, what ``cmd``
    indexes, each genome into ``subdir`` of the index (None: no contig read). Each of
    those directories gets the record of what it holds (index_fit.write_index_meta)
    before the index goes into place. If a search holds the index's build lock by then,
    the run stops
    (_refuse_locked_build); if another run has put the index in place meanwhile,
    that one is kept and this build discarded. With ``need_bin`` (the index of a
    genome, not of the fake-indel contigs, which may hold no site), it fails too
    when the command has written no .bin at all: every search refuses such an index.
    ``indel_logs``, for an INDELS index: the dataset's indel logs, whose windows each
    sub-index records it was built from (indel_window; _indel_log_window). Returns True
    when this build went into place.
    """
    import errno
    import crispritz_bins

    lib = os.path.join(workdir, "genome_library")
    final = os.path.join(lib, name)
    try:
        os.makedirs(lib, exist_ok=True)
    except OSError as e:
        _unwritable(lib, e)

    def build(tmp):
        built = os.path.join(tmp, "genome_library", engine_name or name)
        code = subprocess.call(cmd, cwd=tmp, **kwargs)
        if code != 0 or not os.path.isdir(built):
            error(f"{failure} (expected {final})")
        unread = index_fit.unreadable_bin(built, every=True)
        if unread:
            wrote = (f"{failure}: the installed CRISPRitz wrote "
                     f"{os.path.relpath(unread[0], built)} in index format {unread[1]}")
            if unread[1] not in index_fit.READ_FORMATS:
                error(
                    f"{wrote}, which this CRISPRme does not read (it reads index formats 1 "
                    f"and 2). Install the CRISPRitz this CRISPRme installs with, or use a "
                    f"CRISPRme that reads index format {unread[1]}: nothing was put in place "
                    f"(expected {final})"
                )
            error(
                f"{wrote}, and its crispritz.py says it reads index format "
                f"{index_fit.engine_index_format()} only (its INDEX_FORMAT): its programs and "
                f"its crispritz.py come from two releases. Install CRISPRitz again: nothing "
                f"was put in place (expected {final})"
            )
        cut = crispritz_bins.incomplete_bins(built)
        if cut:
            error(
                f"{failure}: the engine exited 0, but {os.path.relpath(cut[0][0], built)} "
                f"is {cut[0][1]}, as when the disk fills up: nothing was put in place "
                f"(expected {final})"
            )
        unread = indexed is None
        for genome_dir, subdir in indexed[2] if indexed else []:
            missing, cannot = crispritz_bins.missing_bins(
                os.path.join(built, subdir), genome_dir, indexed[0], indexed[1],
                index_fit.engine_index_format())
            if missing:
                fasta, contig, written, wanted = missing[0]
                fasta = os.path.join(genome_dir, fasta)
                error(
                    f"{failure}: the engine exited 0, but "
                    + (f"wrote {written} of the {wanted} .bin of {contig} ({fasta})" if written
                       else f"wrote no .bin for {contig} ({fasta}), which holds a target")
                    + ", as when the disk's inode table or a file-count quota is full: "
                    f"nothing was put in place (expected {final})"
                )
            unread = unread or bool(cannot)
        if need_bin and not any(f.endswith(".bin") for _top, _dirs, files in os.walk(built)
                                for f in files):
            genomes = ", ".join(g for g, _sub in indexed[2]) if indexed else "the genome"
            error(
                f"{failure}: the engine exited 0 but wrote no .bin, as when no sequence "
                f"of {genomes} holds a site of this PAM, and every search refuses an "
                f"index with none: nothing was put in place (expected {final})"
            )
        for top, _dirs, _files in os.walk(built) if unread else ():
            probe = os.path.join(top, ".build-index-only-probe")
            try:
                os.close(os.open(probe, os.O_WRONLY | os.O_CREAT | os.O_EXCL))
            except OSError as exc:
                if exc.errno in (errno.ENOSPC, errno.EDQUOT):
                    error(
                        f"{failure}: the engine exited 0, but the disk or its inode table "
                        f"is full ({exc}), so it may have left out the .bin of a contig: "
                        f"nothing was put in place (expected {final})"
                    )
                continue
            os.remove(probe)
        # what each index holds, recorded in it before it goes into place: of an INDELS
        # index, in each chromosome's sub-index, those with no .bin among them, whose
        # record is the only one of the format they were built in
        for _genome_dir, subdir in indexed[2] if indexed else []:
            if os.path.isdir(os.path.join(built, subdir)):
                why = index_fit.write_index_meta(
                    os.path.join(built, subdir), indexed[0], built=True,
                    indel_window=_indel_log_window(indel_logs, subdir) if indel_logs else None)
                if why:
                    print(f"Note: {why}", flush=True)
        _refuse_locked_build(final)
        if not os.path.isdir(final):
            try:
                os.rename(built, final)
                return True
            except OSError:
                if not os.path.isdir(final):
                    raise
        print(
            f"{final} appeared while this run was building it (another run built "
            f"it): keeping that one, and discarding this run's build.",
            flush=True,
        )
        return False

    return _in_build_dir(lib, ".build-index-only-", build)


def build_index_only() -> None:
    """Pre-builds the CRISPRitz reference index for a genome+PAM+bulge combo.

    Exposes the index-build step that ``complete-search`` otherwise performs
    implicitly, so an index can be constructed once (e.g. on a large machine)
    and reused across many searches. The produced directory
    (``genome_library/<guide>-<PAM>_<bMax+1>_<genome>``, ``<PAM>-<guide>_...`` for a 5'
    PAM: _index_to_build) is byte-for-byte the same one ``complete-search`` builds, so no
    extra bookkeeping is required: a later search with matching
    --genome/--pam/--bDNA/--bRNA finds and reuses it.
    """
    args = input_args[2:]  # retrieve build-index-only input arguments
    if "--help" in args:
        _show_help(print_help_build_index, "--help" in args)
    # working directory under which genome_library/ is created (mirrors the
    # current_working_directory complete-search uses to locate genome_library/)
    workdir = os.getcwd()
    if "--path" in args:
        workdir = os.path.abspath(args[args.index("--path") + 1])
        if not os.path.isdir(workdir):
            error(f"The working directory {workdir} does not exist")
    genomedir = _check_genome(args, workdir, "build-index-only")  # reference genome folder
    pamfile = _check_pam(args)  # PAM file
    thread = _check_threads(args, "--thread" in args)  # number of threads
    bDNA = _check_bdna(args, "--bDNA" in args)  # DNA bulges
    bRNA = _check_brna(args, "--bRNA" in args)  # RNA bulges
    bMax = max(bDNA, bRNA)  # maximum number of bulges
    # optional human-friendly label for the finished index; written to a
    # .display_label sidecar so the web index list / search form shows it
    # instead of the auto <motif>_<N>_<genome> convention (falls back to the
    # convention when absent — see pages_utils._friendly_index_label).
    display_name = None
    if "--name" in args:
        display_name = args[args.index("--name") + 1].strip()
    if bMax == 0:
        sys.stderr.write(
            "Nothing to do: a genome index is only required for bulge-enabled "
            "searches (--bDNA/--bRNA > 0). Zero-bulge searches run directly on "
            "the FASTA with no index.\n"
        )
        sys.exit(0)
    _check_genome_layout(genomedir)  # before anything is built from it
    # an index built before the headers were written as >id would be taken as present
    from genome_layout import describe_index_problems

    for _problem in describe_index_problems(os.path.join(workdir, "genome_library"),
                                            os.path.basename(genomedir)):
        error(_problem)
    # derive the true PAM string exactly as complete-search does (see the PAM
    # parsing block in complete_search), so the index folder name matches the
    # one a later search will look for
    with open(pamfile, "r") as pf:
        pam_char = pf.readline()
        idx_val = int(pam_char.split(" ")[-1])
        end_idx = abs(idx_val)
        if idx_val < 0:  # 5' PAM (e.g. Cas12a)
            pam_char = pam_char.split(" ")[0][0:end_idx]
        else:  # 3' PAM (e.g. SpCas9)
            pam_char = pam_char.split(" ")[0][end_idx * (-1):]
    genome_ref = os.path.basename(genomedir)
    library = os.path.join(workdir, "genome_library")
    # complete-search indexes with bMax+1 ("for alignments starting with gaps"), since 2.10.0
    # under the name that says the guide length and the side; one of the older name in
    # place that is this index is kept (_index_to_build)
    idx_folder = _index_to_build(library, pam_char, bMax + 1, genome_ref, pamfile, idx_val > 0)
    index_name = os.path.basename(idx_folder)
    vcf_given = "--vcf" in args
    # Every output this run uses or builds, each with what its build lock guards
    # besides it. While a search holds one of those locks, the run stops before it
    # builds anything (_refuse_locked_build); each step looks again before it uses
    # or builds its output, as a search may have started since.
    _outputs = [(idx_folder,)]
    if vcf_given:
        vcfdir = _build_index_vcfdir(args, workdir)
        vcf_name = os.path.basename(vcfdir.rstrip("/"))
        enriched = os.path.join(workdir, "Genomes", f"{genome_ref}+{vcf_name}")
        indels_out = os.path.join(workdir, "Genomes", f"{genome_ref}+{vcf_name}_INDELS")
        dict_folder = os.path.join(workdir, "Dictionaries", f"dictionaries_{vcf_name}")
        indel_dict = os.path.join(workdir, "Dictionaries", f"log_indels_{vcf_name}")
        snp_idx = _index_to_build(library, pam_char, bMax + 1, f"{genome_ref}+{vcf_name}",
                                  pamfile, idx_val > 0)
        indels_idx = snp_idx + "_INDELS"
        _outputs += [(enriched, indels_out), (snp_idx,), (indels_idx,)]
        # a sites-only dataset (the mega): no genotypes for the tiers or the phased indel
        # store, which it does not get (STEP 1b, 1c); what does build its registry is said
        _sites_only = _sites_only_build(vcfdir)
    for _out in _outputs:
        _refuse_locked_build(*_out)
    # An index already in place is kept, and pamfile recorded on it: not over a record of
    # the other side of the guide, or one that does not tell (an index of the older name in
    # place that is another is left beside this one's: _index_to_build).
    _refuse_other_side_build(idx_folder, pamfile)
    if vcf_given:
        _refuse_other_side_build(snp_idx, pamfile)
    # (nor on an index built for a guide too short for pamfile)
    _refuse_short_build(idx_folder, pamfile, bDNA, bRNA)
    if vcf_given:
        _refuse_short_build(snp_idx, pamfile, bDNA, bRNA)
    # A dataset whose finished enrichment is not in place is enriched anew (STEP 1): not
    # beside what an earlier enrichment of another CRISPRitz left -- its dict-less tiers and
    # its indexes, kept (the tiers taken as emitted, an index in place as built) -- which a
    # search would read with the new one, disagreeing with it in its SNPs, nor, for a
    # sites-only dataset, beside the windows of its kit, which no enrichment of its VCFs
    # writes (indel_window.reenrichment_refusal). Refused before anything is built. One in
    # place whose fake-indel genome its indel logs do not describe (two enrichments) is
    # refused before anything is built too, not after the reference index, which takes
    # hours on a whole genome (indel_window.fake_genome_refusal; checked again below, as the
    # enrichment is taken).
    if vcf_given and not (os.path.isdir(enriched)
                          and not os.path.isdir(os.path.join(enriched, ".building"))):
        _why = indel_window.reenrichment_refusal(workdir, genome_ref, vcf_name, vcf_dir=vcfdir)
        if _why:
            error(_why[0].upper() + _why[1:])
    elif vcf_given:
        _why = indel_window.fake_genome_refusal(workdir, genome_ref, vcf_name, vcf_dir=vcfdir)
        if _why:
            error(_why[0].upper() + _why[1:])
    # A search takes the index and the variant genomes of a genome by the folder's name
    # alone: not those of another folder of the name, which this run would say are
    # "already present", and of a folder outside Genomes/ an index recorded from it before
    # its FASTA files changed is removed and built again (as a search does)
    record_source = _check_genome_name_is_its_own(
        genomedir, "_", bMax, pam_char, False, idx_val > 0, bDNA, bRNA,
        index_fit.pam_file_spacer(pamfile) or 0, cwd=workdir, command="build-index-only")
    # The build directories that killed runs left (_reclaim_build_dirs) are removed
    # first, whatever this run goes on to build: a search may have built since what
    # one of them was building, and then no build here would reclaim it.
    _reclaim_build_dirs(os.path.join(workdir, "genome_library"), ".build-index-only-")
    _reclaim_build_dirs(os.path.join(workdir, "Genomes"), ".build-index-only-enrich-")
    if vcf_given:
        # and those the enrichment stages its dictionaries in (_in_build_dir's stage)
        _reclaim_build_dirs(os.path.join(workdir, "Dictionaries"), ".build-index-only-dicts-")
        # and the SNP overlay's, beside each fake-indel FASTA of this dataset
        # (overlay_indel_snps.overlay_fake_chromosome)
        try:
            _fakes = sorted(os.listdir(indels_out))
        except OSError:
            _fakes = []
        for _fake in _fakes:
            if _fake.startswith("fake_"):
                _reclaim_build_dirs(os.path.join(indels_out, _fake), ".overlay-")
    # ---- reference index ------------------------------------------------------
    if os.path.isdir(idx_folder):
        # one with no .bin (as one built from a folder with no .fa at its top was,
        # before _check_genome_layout) is no index: every search skips it and builds
        # its own, so this run would end done with none
        if not any(f.endswith(".bin") for f in os.listdir(idx_folder)):
            error(
                f"The reference index {idx_folder} holds no .bin file, as one built from "
                f"a genome folder with no .fa file at its top does, and no search uses "
                f"it: remove it (rm -rf '{idx_folder}', or remove the index in the web "
                f"Settings page) and run build-index-only again."
            )
        # nor one that lacks the trees of a FASTA of the genome folder (index_coverage):
        # every search of it would lose that chromosome's sites
        _gaps = index_coverage.problems(idx_folder, genomedir, idx_val < 0)
        if _gaps:
            error(index_coverage.message(idx_folder, _gaps, "run build-index-only again."))
        print(f"Reference index already present: {idx_folder}", flush=True)
    else:
        print(
            f"Building reference index {index_name} (bMax {bMax + 1}, "
            f"{thread} thread(s))...",
            flush=True,
        )
        # exactly the invocation complete-search uses; it writes the index under
        # its working directory as genome_library/<index_name> (_build_index_dir).
        # It runs through the shell, as every engine command here does: the engine
        # gets the argv that shell builds from the paths a user gives, and a list
        # could differ from it (a path with a space, a quote or a glob character).
        # So a SIGTERM to this run alone ends the shell, not the engine under it,
        # which runs on until its current step ends: nothing it writes goes into
        # place, and a build directory it keeps from going is reclaimed later.
        index_cmd = (
            f"crispritz.py index-genome {genome_ref} {genomedir}/ {pamfile} "
            f"-bMax {bMax + 1} -th {thread}"
        )
        if _build_index_dir(
            index_cmd, workdir, index_name, "Reference genome indexing failed",
            indexed=(pamfile, bMax + 1, [(genomedir, "")]), need_bin=True,
            engine_name=f"{pam_char}_{bMax + 1}_{genome_ref}", shell=True,
        ):
            print(f"Index built: {idx_folder}", flush=True)
            if record_source:  # the folder it holds, as complete-search records it
                stamp_index_source(workdir, genomedir, idx_folder)
    _write_pam_build(idx_folder, pamfile)
    _write_index_meta(idx_folder, pamfile)
    if not vcf_given:
        _write_display_label(idx_folder, display_name)
        print(
            "It will be reused automatically by complete-search runs launched from "
            "this working directory (or pointed here with --index-path) that use the "
            "same genome, PAM and bulge settings.",
            flush=True,
        )
        return
    # ---- variant (enriched SNP + indels) index --------------------------------
    # Pre-build the variant-aware index so the first variant search does not pay
    # the (slow) enrichment + indexing cost. This mirrors STEP 1-2 of the search
    # pipeline (submit_job_automated_new_multiple_vcfs.sh) exactly, producing the
    # same folder names a later search looks for.
    import shutil
    import gzip
    from glob import glob as _glob

    # crispritz add-variants needs per-chromosome VCF files; transparently split a
    # single multi-chromosome VCF so a user-provided dataset "just works" (no-op when
    # the folder is already per-chromosome, e.g. the shipped datasets).
    _ensure_per_chromosome_vcfs(vcfdir)
    _refuse_vcf_of_no_fasta(vcfdir, genomedir)
    # OPTIONAL --samplesID: a listing file (one samplesID filename per line under
    # samplesIDs/, the same format complete-search uses; combined panels list both
    # 1000G and HGDP). When given, the build ALSO emits the ADDITIVE dictless tiers
    # (Tier-0 registry + Tier-1 genotype store) per chromosome, alongside the dicts,
    # so a freshly-built variant index carries the fast-post-analysis tiers. Absent
    # => dicts only (legacy behavior, unchanged).
    samples_listing = None
    if "--samplesID" in args:
        try:
            samples_listing = os.path.abspath(args[args.index("--samplesID") + 1])
        except IndexError:
            error("Missing input for --samplesID. A samples listing file must be "
                  "specified")
        if not os.path.isfile(samples_listing):
            error(f"The file specified for --samplesID does not exist: "
                  f"{samples_listing}")

    def _indel_bases(indels_dir):
        # the bases of the fake-indel genome in indels_dir, up to the first FASTA that
        # holds some: 0 for a variant dataset with no indels (STEP 3)
        _bases = 0
        for _fk in _glob(os.path.join(indels_dir, "fake_*", "*.fa")):
            try:
                with open(_fk) as _fh:
                    for _ln in _fh:
                        if not _ln.startswith(">"):
                            _bases += len(_ln.strip())
                if _bases:
                    break
            except OSError:
                pass
        return _bases

    def _indels_subindexes():
        # each chromosome's fake-indel genome, and the directory of the INDELS index it is
        # indexed into, as pool_index_indels.py indexes them (it indexes no contig with an
        # underscore in its name, and says which, nor a genome of headers alone: no indel)
        _subs = []
        try:
            _fakes = sorted(os.listdir(indels_out))
        except OSError:
            _fakes = []
        for _fk in _fakes:
            if ("chr" in _fk and os.path.isdir(os.path.join(indels_out, _fk))
                    and "_" not in _fk[len(f"fake_{vcf_name}_"):]):
                _subs.append((os.path.join(indels_out, _fk),
                              f"{pam_char}_{bMax + 1}_fake{_fk.split('_')[-1]}"))
        return _subs

    def _holds_indels(fake_dir):
        # whether a chromosome's fake-indel genome holds the window of an indel
        try:
            for _fa in os.listdir(fake_dir):
                if _fa.endswith((".fa", ".fasta")):
                    with open(os.path.join(fake_dir, _fa)) as _fh:
                        if any(_ln.strip() and not _ln.startswith(">") for _ln in _fh):
                            return True
        except (OSError, UnicodeDecodeError):
            pass
        return False

    # STEP 1: enrich the genome with the VCF (crispritz add-variants). add-variants
    # writes a fixed-name variants_genome/ in its cwd, so run it in a hidden build
    # directory of Genomes/ (_in_build_dir; never one of the search's run_*), then
    # move the outputs into place.
    _refuse_locked_build(enriched, indels_out)
    # what the SNP overlay of the fake-indel genome printed, and the bases it coded
    # (STEP 3 prints them)
    _overlaid = []
    _snp_overlay = os.environ.get("CRISPRME_INDEL_SNP", "1") in ("1", "true", "True", "yes")
    # where STEP 1b and 1c write the dict-less tiers and the indel genotype store, each
    # marked unfinished meanwhile (_mark_unfinished); a fresh enrichment marks them as
    # it goes into place, and _tiers_marked says it did so for the tiers
    _reg_dir = os.path.join(workdir, "Dictionaries", f"registry_{vcf_name}")
    _igt_dir = os.path.join(workdir, "Dictionaries", f"indel_genotypes_{vcf_name}")
    _reg_made = not os.path.isdir(_reg_dir)
    _tiers_marked = []

    def _overlay_in_place():
        # [indel-snp] The SNP overlay of a fake-indel genome already in place: one that
        # came another way (a kit, an earlier release, a search's own enrichment), or
        # this release's own, overlaid already, which it leaves as it is. Each FASTA is
        # rewritten whole or not at all (overlay_fake_chromosome), but a run stopped
        # partway leaves some overlaid and some not, from which a search would build an
        # INDELS index blind to the SNPs on the others, kept by every later run: so the
        # fake-indel genome is marked unfinished meanwhile (_mark_unfinished), and a
        # search refuses to build an INDELS index from it. It is marked just before the
        # first FASTA that changes, and one none of whose FASTAs changes (this release's
        # own, as a second PAM or bulge budget is built on it) is neither marked nor
        # rewritten: it holds up no search. A mark a stopped run left is taken away at
        # the end either way. Under _with_cleanup, a SIGTERM or SIGHUP lets it remove its
        # temporary file; one a SIGKILL leaves holds this run's owner record, for a later
        # run to remove. What it prints is held for STEP 3.
        import contextlib
        import io

        _said, _coded, _marked = io.StringIO(), [], []
        _owner = "".join(f"{k}={v}\n" for k, v in _build_dir_owner().items())
        # (a mark there as it begins: a run stopped as it overlaid it, or one at it now)
        _was_marked = os.path.isdir(os.path.join(indels_out, ".building"))

        def _mark():
            if not _marked:
                _mark_unfinished(indels_out)
                _marked.append(1)

        try:
            import overlay_indel_snps as _ois
            with contextlib.redirect_stdout(_said):
                _n = _with_cleanup(
                    lambda: _ois.main(["overlay_indel_snps", indels_out, enriched,
                                       indel_dict], owner=_owner, coded=_coded,
                                      before_write=_mark),
                    lambda: None,
                )
        except Exception as _ois_err:
            print(_said.getvalue(), end="", flush=True)
            error(
                f"The SNP overlay of the fake-indel genome {indels_out} failed "
                f"({_ois_err}), so {os.path.basename(indels_idx)} is not built. "
                f"Each fake-indel FASTA there is whole, overlaid or as it was: "
                f"run build-index-only again once that is fixed."
            )
        # It runs only while no INDELS index is built from this genome, or after a run
        # stopped as it overlaid it (STEP 1, STEP 3). An INDELS index there now, or one a
        # search is building, came from FASTAs not all overlaid yet where one changed
        # meanwhile -- this run marked the genome, or a mark was there as it began or is
        # there now -- built by a search that got past its check of the mark before it
        # was set, or by one that did not check it: it is blind to the SNPs on the
        # others, and every later run kept it. One a search still builds stops the run,
        # the mark left for the next run; one built is removed, and built again at STEP
        # 3. One built while no FASTA changed and no mark was there (a search goes on
        # then: there is nothing to refuse) came from the FASTAs this run indexes, and
        # is kept: the search that built it may be searching it.
        _refuse_locked_build(indels_idx)
        if os.path.isdir(indels_idx) and (
                _marked or _was_marked or os.path.isdir(os.path.join(indels_out, ".building"))):
            print(
                f"Removing {indels_idx}: it was built from the fake-indel genome while its "
                f"SNP codes were going on, blind to those not on yet. This run builds it "
                f"again.",
                flush=True,
            )
            _in_build_dir(os.path.join(workdir, "genome_library"), ".build-index-only-",
                          lambda tmp: os.rename(indels_idx, os.path.join(tmp, "removed")))
        _unmark_unfinished(indels_out)
        _overlaid.append((_said.getvalue(), _n, _coded[0]))
        # Any other INDELS index of this dataset came from the FASTAs as they were, before
        # these codes: a search before 2.8.1 built one from an enrichment of its own, with
        # none, and every later run kept it. Gone, a later search rebuilds it from the
        # FASTAs as they are now.
        if _marked or _was_marked:
            for _other in _glob(os.path.join(workdir, "genome_library",
                                             f"*_{genome_ref}+{vcf_name}_INDELS")):
                if (os.path.normpath(_other) != os.path.normpath(indels_idx)
                        and not os.path.isdir(_other + ".lock")):
                    print(
                        f"Removing {_other}: it was built from the fake-indel genome before "
                        f"its SNP codes, so it is blind to a SNP beside an indel. A search "
                        f"that needs it builds it again.",
                        flush=True,
                    )
                    _in_build_dir(os.path.join(workdir, "genome_library"), ".build-index-only-",
                                  lambda tmp, _o=_other: os.rename(_o, os.path.join(tmp, "removed")))

    def _enriched_already():
        # an enriched genome is there for a finished enrichment, but for one this command
        # put in place marked unfinished, with the rest of it to go in after it (_place
        # below), and a run stopped before that ended
        return os.path.isdir(enriched) and not os.path.isdir(os.path.join(enriched, ".building"))

    _reused = _enriched_already()  # (an enrichment in place: _enrichment_window_notes)
    if not _reused:
        print(f"Enriching {genome_ref} with {vcf_name} (add-variants)...", flush=True)
        # Ensure workdir/Genomes exists: the enriched genome lands here, but --genome
        # may point at a reference staged ELSEWHERE (not under workdir), so this dir
        # need not pre-exist. (It happened to exist when the reference was staged under
        # workdir/Genomes; don't rely on that.)
        os.makedirs(os.path.join(workdir, "Genomes"), exist_ok=True)

        def _enrich(tmp, staging):
            variants_tmp = os.path.join(tmp, "variants_genome")
            snps_tmp = os.path.join(variants_tmp, "SNPs_genome")

            def _taken():
                # a search took this enrichment on while this run enriched (the run
                # stops), or another run finished it: leave what it writes or wrote be
                if not (os.path.isdir(enriched + ".lock") or _enriched_already()):
                    return False
                _refuse_locked_build(enriched, indels_out)
                print(
                    f"{enriched} appeared while this run was enriching it (another run "
                    f"built it): keeping that one, and discarding this run's enrichment.",
                    flush=True,
                )
                return True

            code = subprocess.call(
                f"crispritz.py add-variants {vcfdir}/ {genomedir}/ true",
                shell=True,
                cwd=tmp,
            )
            if code != 0:
                error(f"Genome enrichment (add-variants) failed on {vcf_name}")
            if _taken():
                return
            # Compress the per-chromosome dicts (my_dict_*.json -> .json.gz, log*.txt ->
            # .txt.gz) so the published index ships them ~3.5x smaller (~40-50GB not
            # ~152GB for 1000G+HGDP) and the variant post-analysis reads them gzipped on
            # the fly (no 150GB decompress). pigz (parallel) when available, else Python
            # gzip. Mirrors _make_index_tarball's pigz preference. That takes minutes at
            # that scale, so it is done here, before anything goes into place: the
            # dictionaries alone pass complete-search's pre-flight check for a prebuilt
            # variant index. A compression that fails puts nothing in place.
            _pigz = shutil.which("pigz")
            _dicts = _glob(os.path.join(snps_tmp, "*.json"))
            _logs = _glob(os.path.join(snps_tmp, "log*.txt"))
            for _files in (_dicts, _logs):
                if not _files:
                    continue
                _why = None
                if _pigz:
                    _code = subprocess.call([_pigz, "-f", "-p", str(thread), *_files])
                    if _code != 0:
                        _why = f"pigz exit status {_code}"
                else:
                    try:
                        for _f in _files:
                            with open(_f, "rb") as _src, gzip.open(_f + ".gz", "wb") as _dst:
                                shutil.copyfileobj(_src, _dst)
                            os.remove(_f)
                    except Exception as _gz_err:  # noqa: BLE001 - any failure is fatal
                        _why = str(_gz_err)
                if _why:
                    error(
                        f"Compressing the {vcf_name} dictionaries failed ({_why}): "
                        f"nothing of the enrichment was put in place."
                    )
            if _taken():  # (again: a search may have started while this run compressed)
                return
            # [indel-snp] The SNP codes go onto the fake-indel genome here, before any of
            # it is in place, so that it never is without them: a complete-search that
            # finds no INDELS index builds one from the fake-indel genome in place
            # (pool_index_indels.py, which adds none), and every later run keeps that
            # one. Added at STEP 3 only, they were missing from it after a run stopped in
            # between, and it was blind to the SNPs beside an indel. STEP 3 prints what
            # the overlay prints, as before; an enrichment that came another way (a kit,
            # an older release) gets them in place (_overlay_in_place). An overlay that
            # fails puts nothing in place.
            _said = None
            if _snp_overlay and _indel_bases(variants_tmp):
                import contextlib
                import io

                _said, _coded = io.StringIO(), []
                try:
                    import overlay_indel_snps as _ois
                    with contextlib.redirect_stdout(_said):
                        _n = _ois.main(["overlay_indel_snps", variants_tmp,
                                        os.path.join(snps_tmp, f"{genome_ref}_enriched"),
                                        snps_tmp], coded=_coded)
                except Exception as _ois_err:
                    print(_said.getvalue(), end="", flush=True)
                    error(
                        f"The SNP overlay of the {vcf_name} fake-indel genome failed "
                        f"({_ois_err}): nothing of the enrichment was put in place."
                    )
                if _taken():  # (and again: the overlay reads each enriched chromosome whole)
                    return
            # Each set of dictionaries is put together whole in a hidden directory of
            # Dictionaries/ (_in_build_dir's stage), while nothing of the enrichment is in
            # place: with Dictionaries on a file system or mount of its own, that copies
            # them (40-50 GB at 1000 Genomes scale), and a search then refuses the dataset
            # up front, as a later run enriches it again.
            os.makedirs(os.path.dirname(dict_folder), exist_ok=True)
            _stage = staging()
            _staged = (os.path.join(_stage, os.path.basename(dict_folder)),
                       os.path.join(_stage, os.path.basename(indel_dict)))
            for _to, _files in zip(_staged, (_dicts, _logs)):
                os.makedirs(_to)
                for f in _files:
                    shutil.move(f + ".gz", _to)
            if _taken():  # (a copy takes a while)
                return
            # This block only runs on a FRESH enrichment (no finished one in place), so any
            # pre-existing dataset-specific output dirs are stale/partial from a prior
            # aborted build -- an enriched genome still marked unfinished too. Clear them
            # first, else a move onto an existing fake_chrN / dict raises "Destination path
            # already exists" (issue #54).
            for _d in (indels_out, dict_folder, indel_dict, enriched):
                if os.path.isdir(_d):
                    shutil.rmtree(_d)

            # Then only renames, within Genomes and within Dictionaries, done in moments:
            # the fake-indel genomes, the enriched genome -- marked unfinished until the
            # rest is in place (_enriched_already) -- the dictionaries, and the indel logs.
            # A search needs both sets of dictionaries and refuses the marked genome, so a
            # run that ends before the last rename leaves nothing that a search or a later
            # run uses: the next run enriches again, clearing what this one renamed. (The
            # dictionaries alone used to pass a search's check: that search enriched the
            # genome itself and failed on the fake-indel genomes in its way, leaving its own
            # dictionaries, uncompressed, which later runs kept.) A Ctrl-C, SIGTERM or
            # SIGHUP meanwhile waits for the last rename (_end_cleanly).
            _mark_unfinished(os.path.join(snps_tmp, f"{genome_ref}_enriched"))

            def _place():
                os.makedirs(indels_out, exist_ok=True)
                for f in _glob(os.path.join(variants_tmp, "fake*")):
                    shutil.move(f, indels_out)
                shutil.move(os.path.join(snps_tmp, f"{genome_ref}_enriched"), enriched)
                os.rename(_staged[0], dict_folder)
                os.rename(_staged[1], indel_dict)
                _unmark_unfinished(enriched)

            # The tiers and the indel genotype store this run writes next (STEP 1b, 1c)
            # are marked unfinished first: a run stopped once the enrichment is in place
            # and before they are written (a signal during the renames ends the run right
            # after them) left an enrichment that a search took for one built without
            # them. Each step takes its mark away as it ends.
            if samples_listing:
                _mark_unfinished(_reg_dir)
                _tiers_marked.append(1)
            if _snp_overlay and not _sites_only:
                _mark_unfinished(_igt_dir)
            _end_cleanly(_place, {})
            if _said is not None:
                _overlaid.append((_said.getvalue(), _n, _coded[0]))

        _in_build_dir(os.path.join(workdir, "Genomes"), ".build-index-only-enrich-", _enrich,
                      stage=(os.path.join(workdir, "Dictionaries"), ".build-index-only-dicts-"))
    else:
        print(f"Enriched genome already present: {enriched}", flush=True)
        # Not one whose fake-indel genome holds other windows than the dataset's indel logs
        # record: the two come from two enrichments (a download installs an index's logs,
        # dictionaries and tiers, not the enrichment they come from, beside one made here by
        # another CRISPRitz), and an index built from it would be read with the other's
        # (indel_window.fake_genome_refusal): its overlay too would misplace every code.
        _why = indel_window.fake_genome_refusal(workdir, genome_ref, vcf_name, vcf_dir=vcfdir)
        if _why:
            error(_why[0].upper() + _why[1:])
        # One that came another way may lack the SNP codes. Overlaid only at STEP 3,
        # after the hours of the steps between, it stayed without them after a run
        # stopped in between, and a complete-search then built the INDELS index from it,
        # blind to the SNPs beside an indel, which every later run kept. So it is
        # overlaid now, unless a search holds its INDELS index's lock, building it from
        # this genome: with that index in place too, as a search before 2.8.1 left one
        # built from an enrichment of its own, which this removes (_overlay_in_place).
        if (_snp_overlay and not os.path.isdir(indels_idx + ".lock")
                and _indel_bases(indels_out)):
            _overlay_in_place()
    # The fake-indel windows of the enrichment the INDELS index is built on, which its indel
    # logs record (indel_window). One that came another way (an earlier release, a kit, a
    # search's own enrichment) may hold windows of another width than the installed
    # CRISPRitz writes (25/27 up to 2.9.1, 30/30 since 2.10.0): every reader takes each
    # window's width from its log row, so its rows are right, but a target that needs more
    # bases than a window holds is in no index. Said, with how to enrich it again.
    for _note in _enrichment_window_notes(enriched, indels_out, indel_dict, genome_ref,
                                          vcf_name, _reused, (snp_idx, indels_idx), vcfdir):
        print(_note, flush=True)
    # STEP 1b (ADDITIVE): emit the dictless tiers (Tier-0 registry + Tier-1 genotype
    # store) per chromosome, FROM the per-sample dicts just produced -- WITHOUT
    # touching the dicts. The search side (new_simple_analysis.py) already CONSUMES
    # these as sibling registry_<vcf>/ + genotypes_<vcf>/ dirs; this is the build
    # side that PRODUCES them. GATED on a usable --samplesID map; GUARDED so a
    # failure logs a WARNING to STDOUT (stderr is fatal here) and does not abort the
    # dict/index build, but for a full disk or quota, an I/O error or no memory left
    # (ends_the_build). Path derivation MIRRORS the search resolvers exactly (the
    # helper swaps the dictionaries_ prefix), so a built install actually uses them.
    # NOTE (AF denominator, #117/#121): the panel denominator (AN) is built by
    # tier0_compile.build_sample_meta over EXACTLY the per-db samplesID files listed
    # here, so those files MUST be VCF-FILTERED to the genotyped samples (the merge
    # script build_combined_panel.sh writes filtered per-db lists + a listing) or the
    # panel would over-count phantom hom-ref individuals and inflate AN.
    db_to_samplesid = _build_db_to_samplesid(samples_listing, workdir)
    if not db_to_samplesid and not samples_listing and not _tiers_marked and any(
            f.startswith("reg_") for f in _listdir(_reg_dir)) and not os.path.isdir(
            os.path.join(_reg_dir, ".building")):
        # The tiers of an earlier build are in place, whole (no _mark_unfinished), and this
        # run, with no --samplesID (as a search's ERROR tells a user to run it, to rebuild
        # an INDELS index), leaves them as they are: it said, loud on stderr, that the index
        # was MISSING them (emptyidx F6).
        _gt_kept = os.path.isdir(os.path.join(workdir, "Dictionaries", f"genotypes_{vcf_name}"))
        if _sites_only or _registry_data_type(_reg_dir) == "sites-only":
            # a finished sites-only install (the mega) built for another PAM: its registry
            # and indel frequencies come from its INFO AF fields, which no --samplesID gives
            print(f"NOTE [build-index-only]: {vcf_name} is a sites-only dataset: its registry "
                  f"({_reg_dir}) and indel frequencies in place are kept as they are. They "
                  f"come from its VCFs' INFO AF fields, not from --samplesID: "
                  f"PostProcess/build_mega_registry.py and PostProcess/build_mega_indel_af.py "
                  f"(seq_script/merge_panels/mega_rebuild.sh runs the whole recipe).",
                  flush=True)
        else:
            print(f"NOTE [build-index-only]: no --samplesID given: the dict-less tiers in place "
                  f"({_reg_dir}{' and its genotype store' if _gt_kept else ''}) are kept as "
                  f"they are, not rebuilt. To rebuild them, run this again with --samplesID.",
                  flush=True)
    elif not db_to_samplesid and _sites_only and not samples_listing:
        # A sites-only dataset (the mega) has no genotypes: no --samplesID would give its
        # tiers, and the WARNING below told the user to run with one (stderr, which fails
        # a CRISPRme stage that reads it). Its registry and indel frequencies come from its
        # VCF's INFO AF fields, built beside this run (seq_script/merge_panels/mega_rebuild.sh).
        print(
            f"NOTE [build-index-only]: {vcf_name} is a sites-only dataset ("
            + ("its VCFs have no sample columns"
               if _sites_only == "no samples" else
               "its one sample is the presence genotype PostProcess/synth_sites_gt.py writes")
            + "): it has no genotypes, so no genotype-counted registry, genotype store or "
            f"phased indel store is built for it here. Its registry and indel frequencies come "
            f"from its INFO AF fields: PostProcess/build_mega_registry.py and "
            f"PostProcess/build_mega_indel_af.py write Dictionaries/registry_{vcf_name}/ and "
            f"Dictionaries/indel_af_{vcf_name}/ (seq_script/merge_panels/mega_rebuild.sh runs "
            f"the whole recipe). "
            + ("Its indels are searchable only from a VCF carrying the presence genotype of "
               "PostProcess/synth_sites_gt.py: the enricher windows an indel a sample carries, "
               "so this build's fake-indel genome holds none."
               if _sites_only == "no samples" else
               f"Strip the presence sample from Dictionaries/log_indels_{vcf_name}/ (its "
               f"SAMPLES column) and remove Dictionaries/dictionaries_{vcf_name}/, which list "
               f"it as a carrier, before the index is used (mega_rebuild.sh does)."),
            flush=True,
        )
        if _tiers_marked:  # (as the enrichment went into place: no tiers come)
            _unmark_unfinished(_reg_dir, _reg_made)
    elif not db_to_samplesid:
        _why = ("no usable samplesID entries (check the --samplesID listing)"
                if samples_listing else "no --samplesID was given")
        loud_warn([
            "WARNING: INCOMPLETE VARIANT INDEX -- the Tier-0 registry will NOT be built.",
            f"Reason: {_why}.",
            "This index is MISSING registry_<vcf>/ + genotypes_<vcf>/, so it will NOT support:",
            "  - fast variant/indel post-analysis (falls back to the slow dict path),",
            "  - the report's variant-count panel + the web dataset (data_type) labelling,",
            "  - publishing to Hugging Face (publish-index needs the registry manifest).",
            "The genome SEARCH still works. To build a COMPLETE, publishable variant index,",
            "re-run build-index-only WITH --samplesID (the per-dataset genotyped sample lists).",
        ])
        if _tiers_marked:  # (as the enrichment went into place: no tiers come)
            _unmark_unfinished(_reg_dir, _reg_made)
    else:
        try:
            import build_dictless_tiers as _bdt
        except Exception as _bdt_err:  # tier modules absent in this deploy
            _bdt = None
            print(
                "WARNING [build-index-only]: dictless tier modules unavailable "
                f"({_bdt_err}); building dicts only. Search falls back to the dict "
                "path.",
                flush=True,
            )
            if _tiers_marked:
                _unmark_unfinished(_reg_dir, _reg_made)
        if _bdt is not None:
            # Enumerate the chromosomes from the dict files just written. A chromosome
            # normally has exactly ONE of my_dict_<chrom>.json / .json.gz (the gzip
            # step removes the plain form); if a partial/interrupted gzip left BOTH,
            # dedupe by <chrom> (preferring the plain form) so its tiers emit once.
            def _chrom_of(_p):
                _s = os.path.basename(_p)[len("my_dict_"):]
                for _suf in (".json.gz", ".json"):
                    if _s.endswith(_suf):
                        return _s[: -len(_suf)]
                return _s
            _by_chrom = {}
            for _p in _glob(os.path.join(dict_folder, "my_dict_*.json.gz")):
                _by_chrom[_chrom_of(_p)] = _p
            for _p in _glob(os.path.join(dict_folder, "my_dict_*.json")):
                _by_chrom[_chrom_of(_p)] = _p  # plain overwrites gz -> plain preferred
            _dict_files = [_by_chrom[_c] for _c in sorted(_by_chrom)]
            if not _dict_files:
                print(
                    "build-index-only: no my_dict_*.json[.gz] found in "
                    f"{dict_folder} -> nothing to emit dictless tiers from.",
                    flush=True,
                )
            print(
                f"Emitting dictless tiers for {len(_dict_files)} chromosome(s) from "
                f"{os.path.basename(dict_folder)} (databases: "
                f"{', '.join(db_to_samplesid)})...",
                flush=True,
            )
            # [tier-parallel] Tier emission is embarrassingly parallel per chromosome
            # (each call writes its own reg_<chrom>/gt_<chrom>). At high-coverage scale
            # the per-chrom dict is multi-GB and peaks at ~150-180GB RSS, so bound
            # concurrency by RAM: CRISPRME_TIER_WORKERS (default 4 -> ~700GB peak).
            # Biggest dicts first so peak-RAM chromosomes don't pile up at the tail.
            # emit_dictless_tiers_guarded never raises and returns a picklable metadata
            # dict (or None), so it is safe to fan out over a fork pool.
            def _tier_chrom(_dfile):
                _stem = os.path.basename(_dfile)[len("my_dict_"):]
                for _suf in (".json.gz", ".json"):
                    if _stem.endswith(_suf):
                        return _stem[: -len(_suf)]
                return _stem
            # Skip chromosomes already emitted so a restart resumes instead of
            # re-reading multi-GB dicts. Key on the .idx sidecars: each writer emits
            # the .bin, then writes its .idx LAST and ATOMICALLY (tmp+os.replace), so a
            # present .idx is the completion marker. The .bin alone is NOT -- a kill
            # mid-write leaves a truncated .bin that a presence check would wrongly
            # accept as done (silently shipping a short tier store).
            _reg_dir = os.path.join(os.path.dirname(dict_folder), f"registry_{vcf_name}")
            _gt_dir = os.path.join(os.path.dirname(dict_folder), f"genotypes_{vcf_name}")

            def _tier_written(_c):
                return (os.path.isfile(os.path.join(_reg_dir, f"reg_{_c}.idx"))
                        and os.path.isfile(os.path.join(_gt_dir, f"gt_{_c}.idx")))

            _tier_jobs = []
            _tier_present = 0
            for _dfile in sorted(_dict_files, key=os.path.getsize, reverse=True):
                _c = _tier_chrom(_dfile)
                if _tier_written(_c):
                    _tier_present += 1
                    continue
                _tier_jobs.append((_dfile, db_to_samplesid, _c, dict_folder))
            if _tier_present:
                print(f"  {_tier_present} chromosome(s) already emitted; resuming "
                      f"{len(_tier_jobs)} remaining", flush=True)
            # The tiers are written in place, chromosome by chromosome, and a search
            # takes them chromosome by chromosome, falling back to the dicts for the
            # rest: a run stopped here (an OOM kill, at ~150-180GB a chromosome) left a
            # part of them that every search used as if it were whole, with no error.
            # So they are marked unfinished (here, or as a fresh enrichment went into
            # place) until this step has emitted every chromosome, and a search refuses
            # them meanwhile (_refuse_unfinished, and the search script's STEP 1).
            if _tier_jobs:
                _mark_unfinished(_reg_dir)
            try:
                _tier_workers = int(os.environ.get("CRISPRME_TIER_WORKERS", "4"))
            except ValueError:
                _tier_workers = 4
            _tier_workers = max(1, min(_tier_workers, len(_tier_jobs) or 1))

            def _tiers_failed(_err):
                # a full disk or quota, an I/O error, no memory left: the only failures
                # the emitter raises (ends_the_build), as every chromosome after would
                # hit them too. The run ends, the tiers left marked unfinished.
                error(
                    f"Emitting the dict-less tiers of {vcf_name} failed "
                    f"({str(_err) or type(_err).__name__}): {_reg_dir} stays marked "
                    f"unfinished, and a search refuses it. Run build-index-only again "
                    f"once that is fixed, which emits the rest."
                )

            def _tiers_killed():
                error(
                    f"Emitting the dict-less tiers of {vcf_name} failed: a worker process "
                    f"died, with one chromosome at a time as well (CRISPRME_TIER_WORKERS "
                    f"sets how many go at once), most likely killed for want of memory: a "
                    f"chromosome can take ~150-180 GB at panel scale. {_reg_dir} stays "
                    f"marked unfinished, and a search refuses it. Run build-index-only "
                    f"again with more memory, which emits the rest. To go without the "
                    f"tiers, remove them (rm -rf '{_reg_dir}' '{_gt_dir}') and run "
                    f"build-index-only from the command line with no --samplesID: searches "
                    f"then read the dictionaries."
                )

            if _tier_workers > 1:
                print(f"  emitting tiers with {_tier_workers} parallel worker(s) "
                      "(RAM-bounded; set CRISPRME_TIER_WORKERS to tune)", flush=True)
            _emitted = _tier_present
            while True:
                try:
                    _emitted += sum(
                        1 for _r in _in_forked_workers(
                            _bdt.emit_dictless_tiers_guarded, _tier_jobs, _tier_workers)
                        if _r is not None
                    )
                    break
                except Exception as _tperr:  # noqa: BLE001 - degrade to one at a time
                    if _bdt.ends_the_build(_tperr):  # (a worker's, raised again here)
                        _tiers_failed(_tperr)
                    _killed = isinstance(_tperr, _BrokenProcessPool)
                    if _tier_workers == 1:
                        if _killed:
                            _tiers_killed()
                        _tiers_failed(_tperr)
                    print("WARNING [tier-parallel]: "
                          + (f"a worker process died, most likely killed for want of "
                             f"memory; set CRISPRME_TIER_WORKERS below {_tier_workers} to "
                             f"start with fewer"
                             if _killed else f"pool failed ({_tperr})")
                          + "; emitting the chromosomes left one at a time.", flush=True)
                    _tier_workers = 1
                    _tier_jobs = [_job for _job in _tier_jobs if not _tier_written(_job[2])]
                    _emitted = len(_dict_files) - len(_tier_jobs)
            print(
                f"Dictless tier emission complete: {_emitted}/{len(_dict_files)} "
                "chromosome(s) emitted (registry_<vcf>/ + genotypes_<vcf>/ siblings "
                "of the dicts).",
                flush=True,
            )
            # A chromosome skipped with a WARNING above leaves a part of the tiers, which
            # a search would use as if it were the whole: the mark stays
            if _emitted < len(_dict_files):
                print(
                    f"WARNING [build-index-only]: the dict-less tiers of "
                    f"{len(_dict_files) - _emitted} of {len(_dict_files)} chromosome(s) of "
                    f"{vcf_name} were not emitted (above), so {_reg_dir} stays marked "
                    f"unfinished and a search refuses it. Run build-index-only again with "
                    f"{vcf_name} and its --samplesID, which emits them, or remove the tiers "
                    f"to search without them (rm -rf '{_reg_dir}' '{_gt_dir}').",
                    flush=True,
                )
            else:
                _unmark_unfinished(_reg_dir, _reg_made)
            # Persist a tiny variant-count manifest so reports can state the
            # database size (SNP variants + genotyped panel sizes) with ZERO VCF
            # access -- summed from the per-chrom registry .idx headers just
            # written. Purely additive; a failure here never affects the build.
            if _emitted:
                try:
                    import json as _json
                    _reg_dir = os.path.join(
                        os.path.dirname(dict_folder), f"registry_{vcf_name}"
                    )
                    _n_records, _dbs = 0, {}
                    for _ix in sorted(_glob(os.path.join(_reg_dir, "reg_*.idx"))):
                        try:
                            with open(_ix) as _fh:
                                _m = _json.load(_fh)
                        except (OSError, ValueError):
                            continue
                        _n_records += int(_m.get("n_records", 0) or 0)
                        if not _dbs and _m.get("databases"):
                            _dbs = _m["databases"]
                    # exact indel count = data lines (minus 1-line header) across the
                    # log_indels log*.txt[.gz] files (one line per indel allele). The
                    # SNP registry does NOT hold indels, so this is the only place the
                    # indel total is captured for the report.
                    _n_indels = None
                    try:
                        import gzip as _gzip
                        _logs = (sorted(_glob(os.path.join(indel_dict, "log*.txt.gz")))
                                 or sorted(_glob(os.path.join(indel_dict, "log*.txt"))))
                        if _logs:
                            _ni = 0
                            for _lg in _logs:
                                _op = (_gzip.open(_lg, "rb") if _lg.endswith(".gz")
                                       else open(_lg, "rb"))
                                _c = 0
                                with _op as _lfh:
                                    while True:
                                        _b = _lfh.read(1 << 20)
                                        if not _b:
                                            break
                                        _c += _b.count(b"\n")
                                _ni += max(0, _c - 1)  # minus header line
                            _n_indels = _ni
                    except Exception:  # noqa: BLE001 - indel count is optional
                        _n_indels = None
                    if _n_records > 0:
                        _payload = {"n_records": _n_records, "databases": _dbs}
                        if _n_indels is not None:
                            _payload["n_indels"] = _n_indels
                        with open(
                            os.path.join(_reg_dir, "variant_count.json"), "w"
                        ) as _out:
                            _json.dump(_payload, _out, indent=2, sort_keys=True)
                        print(
                            f"Wrote variant-count manifest: {_n_records:,} SNPs"
                            + (f" + {_n_indels:,} indels." if _n_indels is not None
                               else " (indel count unavailable)."),
                            flush=True,
                        )
                except Exception as _vc_err:  # noqa: BLE001 - manifest is optional
                    print(
                        f"WARNING [build-index-only]: variant-count manifest not "
                        f"written ({_vc_err}); reports fall back to the .idx headers.",
                        flush=True,
                    )
    # [indel-snp] STEP 1c (ADDITIVE, gated): emit the PHASED indel genotype store so
    # the indel post-analysis can do CONFIRMED-cis SNP+indel co-occurrence. One
    # gt_indel_<chrom>.tsv.gz per chromosome under indel_genotypes_<vcf>/ (sibling of
    # the SNP tiers), and from 2.10.1 its MNV file beside it, gt_mnv_<chrom>.tsv.gz
    # (build_indel_genotypes.store_files): a job per chromosome writes, in one pass over
    # its VCF, whichever of the two is missing or not current
    # (build_indel_genotypes.files_to_write, compile_store_safe), so a store of 2.10.0
    # gains its MNV files and keeps its indel files byte for byte, and a VCF with no MNV
    # gets an MNV file of no record. GUARDED (stdout warning; only a full disk or quota,
    # an I/O error or no memory left aborts); absent -> the post-
    # analysis degrades to PUTATIVE via the log's unphased carriers. Enabled by
    # default (opt-out): set CRISPRME_INDEL_SNP=0 to disable.
    # A sites-only dataset has no phase to store: the presence genotype that makes its
    # indels searchable is no individual's, and a store of it would name that pseudo-sample
    # as every indel's carrier (STEP 1b says so).
    if os.environ.get("CRISPRME_INDEL_SNP", "1") in ("1", "true", "True", "yes") \
            and not _sites_only:
        _big, _ig_left = None, None  # (_ig_left: the chromosomes whose store is not built)
        try:
            import build_indel_genotypes as _big
            os.makedirs(_igt_dir, exist_ok=True)
            _keep = None
            if db_to_samplesid:  # union of the per-db panels (match the SNP tiers)
                _keep = set()
                for _sid in db_to_samplesid.values():
                    if _sid and os.path.isfile(_sid):
                        _keep |= _big._load_panel(_sid)
                _keep = _keep or None
            _n_ig = 0

            def _ig_left_of(_job):
                # the job's files still not written whole (a worker killed meanwhile): each
                # one asked for that is not current yet
                _vf, _ind, _mnv, _kp = _job
                return (_vf, *[_p if _p and not _big.store_is_current(_p) else None
                               for _p in (_ind, _mnv)], _kp)

            # Build (vcf, indel file, MNV file, keep) jobs; detect chrom from the first data
            # line (the filename may not carry it). Skip chromosomes already built so a
            # restart resumes instead of re-streaming 20GB VCFs -- but not a store written
            # before 2.10.0, which holds the indels whose FILTER the search skips too
            # (build_indel_genotypes.store_is_current): it is written again. Each job asks
            # for the files of its chromosome that are missing or not current
            # (build_indel_genotypes.files_to_write), the other None: a chromosome of a
            # store of 2.10.0 for its MNV file alone.
            _ig_jobs = []
            _mnv_alone = 0  # (chromosomes whose indel file is current: their MNV file alone)
            for _vf in sorted(_glob(os.path.join(vcfdir, "*.vcf.gz"))
                              + _glob(os.path.join(vcfdir, "*.vcf"))):
                _chrom = None
                _op = gzip.open(_vf, "rt") if _vf.endswith(".gz") else open(_vf)
                with _op as _fh:
                    for _ln in _fh:
                        if _ln.startswith("#"):
                            continue
                        _cc = _ln.split("\t", 1)[0]
                        _chrom = _cc if _cc.startswith("chr") else "chr" + _cc
                        break
                if _chrom is None:
                    continue
                # Resume only where each file is a COMPLETE, non-truncated gzip -- a
                # size>0 check would skip a file left partial by an OOM/SIGKILL
                # mid-write and silently ship a short store (the gt_indel_chr1 bug).
                _todo = _big.files_to_write(_igt_dir, _chrom)
                if not any(_todo):
                    _n_ig += 1  # already built (resume)
                    continue
                _mnv_alone += _todo[0] is None
                _ig_jobs.append((_vf, _todo[0], _todo[1], _keep))
            _ig_total = _n_ig + len(_ig_jobs)
            # compile_store streams the VCF (low RAM, I/O + gzip bound), so fan out
            # wide -- CRISPRME_INDELGT_WORKERS (default 8). Guarded worker so a single
            # bad chromosome cannot sink the store.
            if _ig_jobs:
                try:
                    _igw = int(os.environ.get("CRISPRME_INDELGT_WORKERS", "8"))
                except ValueError:
                    _igw = 8
                _igw = max(1, min(_igw, len(_ig_jobs)))
                print(f"[indel-snp] building phased indel GT for {len(_ig_jobs)} "
                      f"chromosome(s) with {_igw} parallel worker(s)", flush=True)
                if _mnv_alone:
                    print(f"[indel-snp] {_mnv_alone} of them with a current indel file, "
                          f"kept as it is (a store of CRISPRme 2.10.0): their MNV file "
                          f"alone (gt_mnv_<chrom>.tsv.gz) is added", flush=True)
                # written in place too, a chromosome at a time: marked unfinished
                # until this step has built every chromosome's, both its files, as the
                # tiers above are
                _mark_unfinished(_igt_dir)
                _ig_done = _n_ig
                while True:
                    try:
                        # (compile_store_safe: a tuple for a chromosome written, None for
                        # one skipped with a WARNING)
                        _n_ig += sum(
                            1 for _r in _in_forked_workers(
                                _big.compile_store_safe, _ig_jobs, _igw)
                            if _r is not None
                        )
                        break
                    except _BrokenProcessPool:
                        if _igw == 1:
                            raise
                        print(f"WARNING [indel-snp]: a worker process died, most likely "
                              f"killed for want of memory; set CRISPRME_INDELGT_WORKERS "
                              f"below {_igw} to start with fewer; building the "
                              f"chromosomes left one at a time.", flush=True)
                        _igw = 1
                        _left = [_j for _j in map(_ig_left_of, _ig_jobs) if any(_j[1:3])]
                        _n_ig = _ig_done + len(_ig_jobs) - len(_left)
                        _ig_jobs = _left
            print(f"[indel-snp] phased indel genotype store: {_n_ig} chromosome(s) "
                  f"-> {os.path.basename(_igt_dir)}", flush=True)
            if _n_ig < _ig_total:  # (a chromosome skipped with a WARNING above)
                _ig_left = f"{_ig_total - _n_ig} of {_ig_total} chromosome(s)"
        except Exception as _ig_err:  # noqa: BLE001 - store is optional (-> PUTATIVE)
            # a full disk or quota, an I/O error, no memory left (the only failures the
            # guarded writer raises): every chromosome after would hit them too, so the
            # run ends, the store left marked unfinished
            if _big is not None and _big.ends_the_build(_ig_err):
                error(
                    f"Building the phased indel genotype store of {vcf_name} failed "
                    f"({str(_ig_err) or type(_ig_err).__name__}): {_igt_dir} stays marked "
                    f"unfinished, and a search refuses it. Run build-index-only again "
                    f"once that is fixed, which builds the rest."
                )
            if isinstance(_ig_err, _BrokenProcessPool):
                error(
                    f"Building the phased indel genotype store of {vcf_name} failed: a "
                    f"worker process died, with one chromosome at a time as well "
                    f"(CRISPRME_INDELGT_WORKERS sets how many go at once), most likely "
                    f"killed for want of memory. {_igt_dir} stays marked unfinished, and a "
                    f"search refuses it. Run build-index-only again with more memory, "
                    f"which builds the rest. To go without the store (SNP+indel "
                    f"co-occurrence then stays PUTATIVE), remove it (rm -rf '{_igt_dir}') "
                    f"and run build-index-only with CRISPRME_INDEL_SNP=0."
                )
            print(f"WARNING [indel-snp]: phased indel genotype store not built "
                  f"({_ig_err}); indel post-analysis falls back to PUTATIVE.", flush=True)
            if (_glob(os.path.join(_igt_dir, "gt_indel_*"))  # (a part of it is there)
                    or _glob(os.path.join(_igt_dir, "gt_mnv_*"))):
                _ig_left = "some chromosome(s)"
        # A part of the store, which a search would use as if it were the whole: the
        # mark stays
        if _ig_left and os.path.isdir(os.path.join(_igt_dir, ".building")):
            print(
                f"WARNING [indel-snp]: the phased indel genotype store of {_ig_left} of "
                f"{vcf_name} was not built (above), so {_igt_dir} stays marked unfinished "
                f"and a search refuses it. Run build-index-only again with {vcf_name}, "
                f"which builds it, or remove it to search without it (rm -rf "
                f"'{_igt_dir}').",
                flush=True,
            )
        else:
            _unmark_unfinished(_igt_dir)
    # STEP 2: index the enriched (SNP) genome
    _refuse_locked_build(snp_idx)
    # (one in place before this run, whose enrichment nothing tells: it holds no window. Its
    # INDELS index, built with it, may tell another enrichment than the logs', below)
    _snp_kept = os.path.isdir(snp_idx)
    if not _snp_kept:
        print(f"Building variant index {os.path.basename(snp_idx)}...", flush=True)
        _build_index_dir(
            f"crispritz.py index-genome {genome_ref}+{vcf_name} {enriched}/ "
            f"{pamfile} -bMax {bMax + 1} -th {thread}",
            workdir,
            os.path.basename(snp_idx),
            "Variant genome indexing failed",
            indexed=(pamfile, bMax + 1, [(enriched, "")]),
            need_bin=True,
            engine_name=f"{pam_char}_{bMax + 1}_{genome_ref}+{vcf_name}",
            shell=True,
        )
    else:
        # (of the dataset's chromosomes, as the search reads them: index_coverage)
        _gaps = index_coverage.problems(snp_idx, genomedir, idx_val < 0,
                                        index_coverage.vcf_chroms(vcfdir))
        if _gaps:
            error(index_coverage.message(snp_idx, _gaps, "run build-index-only again."))
        print(f"Variant index already present: {snp_idx}", flush=True)
    # STEP 3: index the indels genome (pool_index_indels.py, as the pipeline does)
    _refuse_locked_build(indels_idx)
    if not os.path.isdir(indels_idx):
        # A variant dataset with NO indels (e.g. a SNP-only VCF) yields empty
        # fake-indel contigs that pool_index_indels cannot index. Detect zero indels
        # and SKIP the indels index gracefully -- the SNP variant index is complete
        # on its own (SNP+indel co-occurrence simply does not apply to an indel-free
        # dataset) -- rather than aborting the whole build with "Indels indexing failed".
        if _indel_bases(indels_out) == 0:
            print(
                f"No indels in {vcf_name} -> skipping the indels index; the SNP "
                f"variant index is complete (SNP+indel co-occurrence N/A for an "
                f"indel-free dataset).",
                flush=True,
            )
        else:
            # A fake-indel genome marked unfinished (a run puts the SNP codes on it in
            # place, or stopped as it did) is not indexed: the INDELS index would be blind
            # to the SNPs on the FASTAs not coded yet, and a search that finds an INDELS
            # index in place does not look at the mark. With the overlay on, this run
            # finishes the codes first (below); under CRISPRME_INDEL_SNP=0 it cannot.
            if not _snp_overlay and os.path.isdir(os.path.join(indels_out, ".building")):
                error(
                    f"{indels_out} is marked unfinished: a build-index-only run is putting "
                    f"the SNP codes on that fake-indel genome, or stopped before it was "
                    f"done, so {os.path.basename(indels_idx)} is not built from it, as it "
                    f"would be blind to the SNPs on the FASTAs not coded yet. Let that run "
                    f"finish, or run build-index-only again to its end with {vcf_name} with "
                    f"CRISPRME_INDEL_SNP=1 (the default), which finishes its SNP codes and "
                    f"builds the index."
                )
            print(f"Building indels index {os.path.basename(indels_idx)}...", flush=True)
            # [indel-snp] Overlay SNP IUPAC codes onto the fake-indel flanks BEFORE
            # indexing so this _INDELS index also finds SNP+indel co-occurring
            # off-targets (searchTST matches IUPAC codes for free -- no -var needed).
            # Enabled by default (opt-out): set CRISPRME_INDEL_SNP=0 to disable. A failed
            # overlay fails the build: an index built after a failure would be SNP-blind
            # where the overlay did not get to. This run's own enrichment was overlaid
            # before it went into place, and one already in place as the run began
            # (STEP 1): what that printed is printed here. One whose overlay did not run
            # then (its INDELS index was there, or locked) is overlaid here, in place.
            if _snp_overlay:
                if not _overlaid:
                    _overlay_in_place()
                _said, _n, _coded = _overlaid[0]
                print(_said, end="", flush=True)
                # (one overlaid before -- this release's own, on a re-run -- changes no
                # base: say it carries its codes, lest "0" read as a failed overlay)
                print(
                    f"[indel-snp] SNP-overlaid the fake-indel genome "
                    f"({_n} flank bases IUPAC-coded"
                    + (f"; it already carries its SNP codes, {_coded} of them"
                       if _coded and not _n else "") + ").",
                    flush=True,
                )
            pool = os.path.join(script_path, "pool_index_indels.py")
            _build_index_dir(
                [
                    sys.executable,
                    pool,
                    f"{indels_out}/",
                    pamfile,
                    pam_char,
                    genome_ref,
                    vcf_name,
                    str(bMax + 1),
                    str(thread),
                ],
                workdir,
                os.path.basename(indels_idx),
                "Indels indexing failed",
                engine_name=f"{pam_char}_{bMax + 1}_{genome_ref}+{vcf_name}_INDELS",
                # each chromosome's fake-indel genome, into its directory of the index
                indexed=(pamfile, bMax + 1, _indels_subindexes()),
                # (whose windows each sub-index records, from the dataset's indel logs)
                indel_logs=indel_dict,
            )
    else:
        # nor one in an index format this install does not search, as the reference and
        # variant indexes are not (_refuse_short_build): a search that builds the INDELS
        # index with a newer CRISPRitz refuses it and leaves it, beside indexes of an older
        # format. It is looked at here, where it is kept: one built while the SNP codes went
        # on was removed above, to be built again.
        _refuse_unreadable_build(indels_idx)
        # nor one without the sub-index of a chromosome whose fake-indel genome holds
        # indels, which every search with bulges refuses (pool_search_indels'
        # _missing_index): one copied in part, or one where a search before 2.8.1 put the
        # sub-indexes of a PAM-less index it served (NNN_<N>_fake<chr>), under the name of
        # the PAM it searched. This run said it was present, and the variant index ready.
        _lacking = [(_fk.split("_")[-1], _sub) for _fk, _sub in _indels_subindexes()
                    if not os.path.isdir(os.path.join(indels_idx, _sub)) and _holds_indels(_fk)]
        if _lacking:
            _held = sorted(_d for _d in os.listdir(indels_idx)
                           if os.path.isdir(os.path.join(indels_idx, _d))
                           and not _d.startswith((".", f"{pam_char}_{bMax + 1}_fake")))
            error(
                f"The INDELS index {indels_idx} has no sub-index for "
                f"{', '.join(_c for _c, _ in _lacking)} "
                f"({', '.join(_sub for _, _sub in _lacking)}): "
                + (f"it holds {', '.join(_held)}, which no search of it reads (as a search "
                   f"before 2.8.1 could leave those of a PAM-less index it served)"
                   if _held else "it is a partial copy, or a build stopped partway")
                + f", and a search with bulges refuses it. Remove it (rm -rf '{indels_idx}') "
                f"and run build-index-only again."
            )
        # nor one built from fake-indel windows other than those the dataset's indel logs
        # record, which every search refuses (pool_search_indels' _window_mismatch): the
        # index and the logs come from two enrichments, and the logs would place every
        # indel row wrong. The variant index of its name, found in place by this run, was
        # built with it, from that enrichment, and goes with it: removed alone, the INDELS
        # index was built anew and that variant index kept, which every search then read
        # with the dataset's dictionaries (W1C-B2R2-2 of the review of wave 1c-a)
        for _fk, _sub in _indels_subindexes():
            _rec = (indel_window.index_window(os.path.join(indels_idx, _sub))
                    if os.path.isdir(os.path.join(indels_idx, _sub)) else None)
            _log = _indel_log_window(indel_dict, _sub)
            if _rec is not None and _log is not None and _rec != _log:
                error(
                    f"The INDELS index {indels_idx} was built from fake-indel windows of "
                    f"{indel_window.describe(_rec)} reference bases (before an indel's REF and "
                    f"after it; {_sub}), while the indel logs {indel_dict} record windows of "
                    f"{indel_window.describe(_log)}: the index and the logs come from two "
                    f"enrichments, and every search refuses them. "
                    + (f"Remove it and the variant index of its name, {snp_idx}, which this "
                       f"run found in place, built with it from the same enrichment, which it "
                       f"holds no window to tell (rm -rf '{indels_idx}' '{snp_idx}'), and run "
                       f"build-index-only again, which builds both from the enrichment in "
                       f"place." if _snp_kept else
                       f"Remove the index (rm -rf '{indels_idx}') and run build-index-only "
                       f"again, which builds it from the enrichment in place.")
                )
        print(f"Indels index already present: {indels_idx}", flush=True)
    _write_pam_build(snp_idx, pamfile)
    _write_index_meta(snp_idx, pamfile)
    _write_display_label(snp_idx, display_name)
    # ADDITIVE: emit the combined samplesIDs/<vcf_name>.samplesID.txt for a MERGED
    # panel so a user who BUILDS + PUBLISHES their own merged index is self-complete
    # (the search's --samplesID listing wants that single combined file). Reuses the
    # already-computed db_to_samplesid map and the ONE union implementation; a strict
    # NO-OP for a single-dataset panel / when --samplesID was absent (empty map).
    # Fully guarded (STDOUT-only; aborts only on a full disk, an I/O error or no memory
    # left) — the index/dicts are already built.
    _emit_combined_samplesid(workdir, vcf_name, genome_ref, db_to_samplesid)
    # A part of the dataset still marked unfinished -- the tiers or the indel genotype
    # store a step above kept marked, as it skipped a chromosome with a WARNING, or a
    # mark another run left, such as one with --samplesID, whose tiers a run without it
    # does not write -- is refused by every search: so this run fails, rather than end
    # as done (the web Settings page shows a build that exits 0 as done), and says what
    # to do
    _redo = f"run build-index-only again to its end with {vcf_name}"
    _gt_dir = os.path.join(workdir, "Dictionaries", f"genotypes_{vcf_name}")
    _parts = [
        (_reg_dir, f"{_redo} and its --samplesID (or build it again in the web Settings "
                   f"page, which passes the dataset's sample list), or remove the dict-less "
                   f"tiers to search without them (rm -rf '{_reg_dir}' '{_gt_dir}')"),
    ]
    # the indel genotype store is read, and its mark taken away (STEP 1c), only with the
    # SNP overlay on: under CRISPRME_INDEL_SNP=0 no search refuses its mark, and no run
    # could clear it. The SNP codes of the fake-indel genome are refused either way, and
    # only a run with the overlay on finishes them; a search reads that genome only to
    # build an INDELS index it does not have yet.
    if _snp_overlay and not _sites_only:
        _parts.append(
            (_igt_dir, f"{_redo}, or remove the phased indel genotype store to search without "
                       f"it (rm -rf '{_igt_dir}')"))
    _parts += [
        (enriched, _redo),
        (indels_out, _redo if _snp_overlay else
         f"{_redo} with CRISPRME_INDEL_SNP=1 (the default), which finishes its SNP codes"),
    ]
    for _part, _do in _parts:
        if os.path.isdir(os.path.join(_part, ".building")):
            _who = f"every search with {vcf_name}" + (
                " that builds an INDELS index from it" if _part == indels_out else "")
            error(
                f"{_part} is still marked unfinished, and {_who} refuses it until a "
                f"build-index-only run has finished it: {_do}."
            )
    print(
        f"Variant index ready: {os.path.basename(snp_idx)} (+ _INDELS). A later "
        f"variant-aware search on {genome_ref} with {vcf_name} reuses it.",
        flush=True,
    )


def print_help_download() -> None:
    """Prints detailed help information for the download functionality."""
    sys.stderr.write(
        "The download functionality fetches CRISPRme reference data from a "
        "HuggingFace dataset repository over HF's CDN — typically much faster and "
        "more reliable than the original UCSC/FTP sources — and places it in the "
        "canonical CRISPRme directory layout (Genomes/, Annotations/, PAMs/, "
        "samplesIDs/, VCFs/, genome_library/). FASTA is decompressed after "
        f"download; VCFs are kept bgzipped. Default repo: {DEFAULT_HF_REPO} "
        "(override with --hf-repo or the CRISPRME_HF_REPO environment "
        "variable).\n"
    )
    sys.stderr.write(
        "Options:\n"
        "\t--what, component to fetch: genome | annotations | pams | samples | "
        "vcf | build-inputs | index | assembly | genotype-oracle | indel-genotypes | all "
        "(all = "
        "genome+annotations+pams+samples, plus the default hg38 reference index so a "
        "reference scan works out of the box; genotype-oracle = the phased genotypes and "
        "indel genotypes of a panel, by default HGDP + 1000 Genomes, into Dictionaries/, "
        "which complete-search --prioritize-observed checks a sites-only dataset's rows "
        "against; an installed index of the panel already brings them; indel-genotypes "
        "(2.10.1) = the MNVs of an installed panel's phased indel genotype store, for an "
        "index downloaded with CRISPRme 2.10.0, whose store has none: `crisprme.py download "
        "--what indel-genotypes --dataset hg38_HPRC` fetches the panel's indel_genotypes_<vcf> "
        "companion (0.61 GB for HPRC) and installs it whole in place of the store where it is "
        "the store installed, file for file, with the MNV file of each chromosome added, and "
        "refuses any other build (DownloadIntegrityError: nothing installed); a search then "
        "reads each MNV's carriers by their phase. A store that has them already costs no "
        "download, and an index of the panel downloaded with them needs none) [REQUIRED]\n"
        "\t--ref, reference genome name for --what genome/index [default: hg38]\n"
        "\t--dataset, variant dataset name for --what vcf / build-inputs / indel-genotypes "
        "(e.g. hg38_HGDP1kGP, "
        "hg38_HPRC, hg38_mega). `--what vcf` fetches the raw per-chromosome VCFs the default "
        "repo hosts (build from scratch: then `build-index-only --vcf VCFs/<dataset> "
        "--samplesID ... --pam ...`): HGDP + 1000 Genomes' and the mega's are the source VCFs "
        "of 2.10.0's indexes, but its hg38_HPRC is HPRC graph v2.0, the input of 2.8.1's "
        "archives; 2.10.0's HPRC index was built from v2.1's normalised VCFs, in "
        f"{FORMAT2_HF_REPO} under build-inputs/hg38_HPRC/ (`hf download {FORMAT2_HF_REPO} "
        "--include \"build-inputs/hg38_HPRC/*\" --repo-type dataset --local-dir .`; put the "
        "VCFs and their .tbi under VCFs/hg38_HPRC/ to build from them); "
        "`--what build-inputs` fetches the PRE-ENRICHED genome kit so build-index-only skips "
        "enrichment and only indexes (fast / new-PAM path; kits exist for a subset of datasets) "
        "[REQUIRED for --what vcf/build-inputs/indel-genotypes]\n"
        "\t--index-name, precomputed index directory name for --what index "
        "(e.g. the reference index 20-NRR_3_hg38, the recommended variant-aware default "
        "20-NRR_3_hg38+hg38_HGDP1kGP (SpCas9 NRR, the default PAM; phased HGDP + 1000 "
        "Genomes, 4,091 samples), or 20-NRR_3_hg38+hg38_HPRC / 20-NRR_3_hg38+hg38_mega; "
        "on the reference and HGDP + 1000 Genomes also 20-NGG_3, 20-NRG_3, the general "
        "index 20-NNNNNNNN_3 (any 3' PAM of up to 8 nt, pruned), SaCas9 22-NNGRRN_3 and "
        "Cas12a TTTN-20_3 and TTTN-23_3, e.g. 20-NGG_3_hg38+hg38_HGDP1kGP; the list is "
        "docs/PRECOMPUTED_INDEXES.md's). Since 2.10.0 a name of this form (guide length and "
        f"side) is fetched from {FORMAT2_HF_REPO}, with its panel's Dictionaries bundle "
        "and genotype store, each fetched once per panel; an index of CRISPRme 2.8.1 "
        "(index format 1: NRR_3_hg38+hg38_HGDP1kGP, NNN_3_hg38, ...) is still fetched by "
        "its own name, from the repos of 2.8.1, and the download names the index of this "
        "release that replaces it "
        "[REQUIRED for --what index]\n"
        "\t--panel, for --what genotype-oracle: the phased panel [default: HGDP1kGP, "
        "i.e. hg38_HGDP1kGP] [OPTIONAL]\n"
        "\t--sample, HPRC individual id for --what assembly (e.g. HG01255) -- fetches "
        "both haplotypes' genome + chain + chromAlias into Assemblies/<sample>/, the "
        "CLI equivalent of the web Data Manager's 'Fetch from HPRC' "
        "[REQUIRED for --what assembly]\n"
        "\t--hf-repo, HuggingFace dataset repo id to fetch from [OPTIONAL]\n"
        "\t--source, for --what genome: hf (HuggingFace, default) | ucsc "
        "(UCSC goldenPath by assembly name, e.g. --ref susScr11) | url "
        "(explicit --url link) [OPTIONAL]\n"
        "\t--url, explicit genome download URL when --source url [OPTIONAL]\n"
        "\t--no-genotypes, for --what index: skip fetching the separate Tier-1 "
        "genotype store (genotypes_<vcf>.tar.gz). A search then runs the "
        "population-level analysis from the bundled Tier-0 registry (each site's "
        "worst case, with no CONFIRMED cis phasing and no carriers but those of an "
        "indel; --per-sample falls back to it with a warning) until the store is "
        "present [OPTIONAL, default: fetch it]\n"
        "\t--path, working directory the CRISPRme dir-tree lives under "
        "[OPTIONAL, default: current directory]\n"
    )
    sys.exit(1)


# Default REFERENCE index published on HF for hg38 (the default NRR PAM, a 20-nt guide,
# bMax 3: CRISPRme 2.10.0's, in FORMAT2_HF_REPO); fetched by ``download --what all`` so a
# simple reference scan works out of the box. Where it cannot be fetched, 2.8.1's
# (index format 1, the older name) is fetched in its place.
DEFAULT_REFERENCE_INDEX_HG38 = "20-NRR_3_hg38"
_FALLBACK_REFERENCE_INDEX_HG38 = "NRR_3_hg38"


def download_data() -> None:
    """Fetches CRISPRme reference components from a HuggingFace dataset repo.

    A fast-CDN alternative to the FTP/UCSC downloads performed by ``setup``:
    genome, annotations, PAMs, sample-ID files, variant VCFs and precomputed
    indexes are pulled from a HuggingFace dataset into the canonical CRISPRme
    layout under the working directory.
    """
    args = input_args[2:]  # retrieve download input arguments
    if "--help" in args or "--what" not in args:
        _show_help(print_help_download, "--help" in args)
    what = args[args.index("--what") + 1]
    repo = args[args.index("--hf-repo") + 1] if "--hf-repo" in args else None
    ref = args[args.index("--ref") + 1] if "--ref" in args else "hg38"
    dataset = args[args.index("--dataset") + 1] if "--dataset" in args else None
    index_name = args[args.index("--index-name") + 1] if "--index-name" in args else None
    # genome source: 'hf' (HuggingFace, default), 'ucsc' (goldenPath by assembly),
    # or 'url' (explicit download link). Only meaningful for --what genome.
    source = args[args.index("--source") + 1] if "--source" in args else "hf"
    url = args[args.index("--url") + 1] if "--url" in args else None
    # ADDITIVE: for --what index, --no-genotypes skips the big Tier-1 genotype
    # store (detection-only; degraded Samples). Default = fetch it.
    genotypes = "--no-genotypes" not in args
    workdir = os.getcwd()
    if "--path" in args:
        workdir = os.path.abspath(args[args.index("--path") + 1])
        if not os.path.isdir(workdir):
            error(f"The working directory {workdir} does not exist")
    # HPRC personal-assembly fetch -- the CLI equivalent of the web Data Manager's
    # "Fetch an individual from HPRC". Downloads both haplotypes' genome + chain +
    # chromAlias into Assemblies/<sample>/ via the same download_hprc_assembly.py the
    # web uses. (Not a HuggingFace component, so handled before the HF-component loop.)
    if what == "assembly":
        if "--sample" not in args:
            error("--what assembly requires --sample <HPRC id>, e.g. --sample HG01255")
        sample = args[args.index("--sample") + 1]
        hprc_script = os.path.join(corrected_web_path, "download_hprc_assembly.py")
        if not os.path.isfile(hprc_script):
            hprc_script = os.path.join(
                os.path.dirname(os.path.abspath(__file__)), "download_hprc_assembly.py"
            )
        code = subprocess.call(
            [sys.executable, hprc_script, sample, "--data-dir", workdir]
        )
        if code != 0:
            error(f"HPRC assembly fetch failed for {sample}")
        print(
            f"Fetched HPRC individual {sample} -> "
            f"{os.path.join(workdir, 'Assemblies', sample)}",
            flush=True,
        )
        return
    # "all" fetches the always-needed reference bundle (variant VCFs are dataset
    # specific, so they are requested explicitly). On hg38 it ALSO fetches the
    # default-PAM REFERENCE index (below) so a simple reference-genome scan works
    # out of the box.
    # The genotype oracle: the phased HGDP + 1000 Genomes genotypes (and indel genotypes)
    # the carrier gate checks a sites-only dataset's rows against (complete-search
    # --prioritize-observed), without the panel's index. (Not one archive, so handled
    # before the component loop.)
    if what == "genotype-oracle":
        panel = args[args.index("--panel") + 1] if "--panel" in args else "HGDP1kGP"
        if not panel.startswith(f"{ref}_"):
            panel = f"{ref}_{panel}"
        try:
            dests = download_genotype_oracle(workdir, repo=repo, panel=panel)
        except (ValueError, ImportError, RuntimeError) as e:
            error(str(e))
        for dest in dests:
            print(f"Genotype oracle: {dest}", flush=True)
        return
    # The MNVs of an installed panel's phased indel genotype store (2.10.1): its companion
    # indel_genotypes_<vcf>, installed whole where it is the store installed with the MNV
    # file of each chromosome added (an install of CRISPRme 2.10.0 has none; a search then
    # reads each MNV's carriers by their phase). Not a component: handled before the loop.
    if what == "indel-genotypes":
        if not dataset:
            error("--what indel-genotypes requires --dataset <the panel>, e.g. --dataset "
                  "hg38_HPRC")
        try:
            dest = download_indel_genotypes(workdir, dataset, repo=repo)
        except (ValueError, ImportError, RuntimeError) as e:
            error(str(e))
        print(f"Phased indel genotype store: {dest}", flush=True)
        return
    if what == "all":
        components = ["genome", "annotations", "pams", "samples"]
    else:
        components = [what]
    for comp in components:
        # A genome from a URL can be another genome of the name: never over what a search
        # and a build would take with it, by that name alone (genome_in_use; the web
        # Settings page refuses an upload the same way)
        if comp == "genome" and source == "url":
            problem = genome_in_use.replace_problem(workdir, ref, "download", web=False)
            if problem:
                error(problem)
        try:
            if comp == "genome" and source in ("ucsc", "url"):
                # non-HuggingFace reference genome (e.g. a UCSC assembly such as
                # the pig susScr11) -> download straight into Genomes/<ref>/
                dest = download_reference_genome(
                    ref, os.path.join(workdir, "Genomes"), source=source, url=url
                )
            else:
                dest = download_component(
                    comp,
                    workdir,
                    repo=repo,
                    ref=ref,
                    dataset=dataset,
                    index_name=index_name,
                    genotypes=genotypes,
                )
        except (ValueError, ImportError, RuntimeError) as e:
            error(str(e))
        print(f"Downloaded {comp} -> {dest}", flush=True)

    # For --what all on hg38, also fetch the default-PAM REFERENCE index so a
    # simple reference-genome scan works immediately. Without it, the first
    # reference search must build the index on demand from the raw genome
    # (correct, but slow). Non-fatal: on any hiccup the genome is still present
    # and the index is built on demand at search time.
    if what == "all" and ref == "hg38":
        _download_default_reference_index(workdir, repo, ref, index_name)


def _download_default_reference_index(workdir: str, repo, ref: str,
                                      index_name: "Optional[str]" = None) -> None:
    """download --what all on hg38: the default-PAM reference index (``index_name`` if
    given), 2.10.0's 20-NRR_3_hg38, else 2.8.1's NRR_3_hg38 where it cannot be fetched (before
    the rebuild is published, or from a repo of 2.8.1's archives alone). The fallback's
    download names no index of 2.10.0 that replaces it (crisprme_hf.successor_index): that is
    the one that just failed, and the note here says why 2.8.1's is fetched. Non-fatal: the
    genome is present, and a search builds the index it needs."""
    candidates = ([index_name] if index_name else
                  [DEFAULT_REFERENCE_INDEX_HG38, _FALLBACK_REFERENCE_INDEX_HG38])
    for k, ref_index in enumerate(candidates):
        try:
            dest = download_component(
                "index", workdir, repo=repo, ref=ref,
                index_name=ref_index, genotypes=False, _note_successor=k == 0,
            )
            print(f"Downloaded reference index {ref_index} -> {dest}", flush=True)
            break
        except (ValueError, ImportError, RuntimeError) as e:
            if k + 1 < len(candidates):
                print(f"NOTE: could not fetch the default reference index {ref_index} "
                      f"({e}); fetching {candidates[k + 1]}, CRISPRme 2.8.1's, in its "
                      f"place.", flush=True)
                continue
            sys.stderr.write(
                f"WARNING: could not fetch the default reference index "
                f"{ref_index} ({e}). The reference genome is present; a reference "
                f"index will be built on demand at the first search.\n"
            )


def print_help_publish_index() -> None:
    """Prints detailed help information for the publish-index functionality."""
    sys.stderr.write(
        "The publish-index functionality uploads a locally built CRISPRitz "
        "reference index (a genome_library/<name> directory, e.g. from "
        "build-index-only) to a HuggingFace dataset repository as a single "
        "compressed archive, so it can later be fetched with "
        "'crisprme.py download --what index'. An HF write token is required "
        "(provide --token or set HF_TOKEN; never commit it), but with --stage-only, which "
        "uploads nothing.\n"
    )
    sys.stderr.write(
        "Options:\n"
        "\t--index, path to the genome_library/<name> index directory to publish "
        "[REQUIRED]\n"
        "\t--hf-repo, HuggingFace dataset repo id to upload to [OPTIONAL]\n"
        "\t--token, HuggingFace write token [OPTIONAL if HF_TOKEN is set]\n"
        "\t--name, optional human-friendly display name for the index (else a "
        "clear convention label is derived from the folder name) [OPTIONAL]\n"
        "\t--dictless, EXCLUDE the per-sample SNP dictionaries "
        "(dictionaries_<vcf>/) from the main tarball — the additive Tier-0 "
        "registry + Tier-1 genotype tiers replace them — while keeping the indel "
        "logs. Without this flag the classic dicts are bundled exactly as before "
        "[OPTIONAL, default: off]. In BOTH modes the small registry_<vcf>/ is "
        "added when present, and a separate genotypes_<vcf>.tar.gz companion is "
        "uploaded when a genotype store exists.\n"
        "\t--replace-companions, for an index of format 2: replace a panel companion "
        "(its Dictionaries bundle or genotype store) the repo holds in another build "
        "[OPTIONAL, default: refused]\n"
        "\t--stage-only <folder>, pack everything the publish would upload into "
        "<folder>/indexes/ (the index's archive, each companion it would upload and its "
        "record), with <folder>/staged.sha256 (the SHA-256 of each archive staged, the lines "
        "indexes/SHA256SUMS takes from it), and upload NOTHING: no token is needed, the "
        "repo's companion records are read anonymously, as the publish reads them, and it "
        "prints the commands that publish the folder in ONE commit of the repo with "
        "indexes/SHA256SUMS (the repo's head, scripts/hf_sha256sums.py --staged, then "
        "scripts/hf_one_commit.py of the folder, which calls HfApi.create_commit and so sends "
        "one commit request for every file at once; not hf upload, which commits each batch as "
        "the batch closes and can split a folder this size into two or three commits), which it "
        "does not run. publish-index otherwise uploads each file in a commit "
        "of its own, so a download in between can meet an index of one build and a bundle of "
        "another (CRISPRme 2.10.1's republish of HPRC goes up so). The folder must be new or "
        "empty [OPTIONAL]\n"
    )
    sys.stderr.write(
        "Where it goes (since 2.10.0): an index of index format 2 (CRISPRitz 2.10.0), or "
        "one named for its guide length and side (20-NRR_3_hg38), to "
        f"{FORMAT2_HF_REPO}, never to the repos CRISPRme 2.8.1 reads ({DEFAULT_HF_REPO}, "
        f"{GENERAL_INDEX_HF_REPO}); an index of format 1 as before. A variant index of "
        "format 2 is published without its panel's Dictionaries, which go once per panel "
        "into the Dictionaries bundle dictionaries-bundle_<vcf>.tar.gz, as its genotype "
        "store goes into genotypes_<vcf>.tar.gz: each is uploaded only where the repo does "
        "not hold it already, the same (its record, <name>.json, gives a fingerprint of what "
        "it holds), and the index's manifest names both, so that a download fetches each "
        "once per panel.\n"
    )
    sys.exit(1)


def publish_index_cmd() -> None:
    """Uploads a locally built reference index to a HuggingFace dataset repo."""
    args = input_args[2:]  # retrieve publish-index input arguments
    if "--help" in args or "--index" not in args:
        _show_help(print_help_publish_index, "--help" in args)
    index_dir = os.path.abspath(args[args.index("--index") + 1])
    repo = args[args.index("--hf-repo") + 1] if "--hf-repo" in args else None
    token = args[args.index("--token") + 1] if "--token" in args else None
    # optional human-friendly display name (else the UI parses a convention label)
    name = args[args.index("--name") + 1] if "--name" in args else None
    # ADDITIVE: --dictless drops the 152GB per-sample SNP dicts from the main
    # tarball (tiers replace them); default off => byte-for-byte-unchanged publish.
    dictless = "--dictless" in args
    # --stage-only <folder>: pack into the folder, upload nothing (2.10.1)
    stage = None
    if "--stage-only" in args:
        at = args.index("--stage-only") + 1
        stage = args[at] if at < len(args) else ""
        if not stage or stage.startswith("--"):
            error("--stage-only needs the folder to pack into, e.g. --stage-only "
                  "/scratch/stage_hg38_HPRC (a new or empty folder)")
        stage = os.path.abspath(stage)
    try:
        # (it says where each archive went, the repo it was routed to included)
        publish_index(
            index_dir, repo=repo, token=token, display_name=name, dictless=dictless,
            replace_companions="--replace-companions" in args, stage_dir=stage,
        )
    except (ValueError, ImportError) as e:
        error(str(e))


def print_help_assembly_search() -> None:
    """Prints detailed help information for the assembly-search functionality.

    Outputs a description of the pipeline and lists all available command-line
    options to stderr, then exits the program.
    """
    sys.stderr.write(
        "The assembly-search functionality searches a fully assembled personal "
        "diploid genome directly -- two haplotype assemblies (e.g. paternal and "
        "maternal) -- instead of inferring variants from population data via a "
        "reference genome + VCF. No --vcf is used: each haplotype assembly IS the "
        "individual's genome. Each haplotype is searched independently with the "
        "same underlying complete-search pipeline, then predictions are lifted "
        "to hg38 (via the supplied chain files) and reconciled: found on both "
        "haplotypes is homozygous-equivalent, found on only one is "
        "heterozygous-equivalent, and predictions with no hg38 equivalent at all "
        "are haplotype-non-mappable -- invisible to any reference-based search.\n"
    )
    sys.stderr.write(
        "Inputs -- either name a registered individual, OR give the 6 paths:\n"
        "\t--assembly-individual, the name of a personal assembly registered under "
        "Assemblies/<name>/ (fetched by download_hprc_assembly.py, or imported/"
        "registered via the web Data Manager). Its metadata.json supplies both "
        "haplotypes' genome/chain/chromAlias, so the 6 flags below are not needed. "
        "[REQUIRED unless the 6 paths below are given]\n"
        "\t--genome-paternal, --genome-maternal, one haplotype's per-chromosome "
        "FASTA folder each [REQUIRED unless --assembly-individual]\n"
        "\t--chain-paternal, --chain-maternal, one haplotype's liftOver chain "
        "file vs. GRCh38 each [REQUIRED unless --assembly-individual]\n"
        "\t--chrom-alias-paternal, --chrom-alias-maternal, one haplotype's "
        "chromAlias file each (tab-separated, columns '# assembly', 'ucsc', "
        "'genbank' -- HPRC-style) [REQUIRED unless --assembly-individual]\n"
        "\t--guide, specify a file containing guide RNAs [REQUIRED]\n"
        "\t--pam, specify a file containing the PAM sequence [REQUIRED]\n"
        "\t--mm, number of mismatches allowed in the search [REQUIRED]\n"
        "\t--bDNA, number of DNA bulges allowed in the search [OPTIONAL; given neither "
        "--bDNA nor --bRNA, 1 DNA + 1 RNA bulge, the default budget, as complete-search's; "
        "given one of them, the other is 0]\n"
        "\t--bRNA, number of RNA bulges allowed in the search [OPTIONAL; as --bDNA]\n"
        "\t--merge, window size (nucleotides) to merge candidate off-targets "
        "using the highest scoring as pivot [default: 3] -- also used as the "
        "locus-clustering threshold when reconciling the two haplotypes, so it "
        "must describe both runs consistently\n"
        "\t--max-total-edits, cap the TOTAL edits (mismatches + bulges) per "
        "alignment [default: mm+bDNA+bRNA, i.e. no additional cap beyond what "
        "--mm/--bDNA/--bRNA already imply -- unlike complete-search, whose own "
        "default of 6 would otherwise drop every alignment with more "
        "edits whenever --mm/--bDNA/--bRNA allow more; set this explicitly to "
        "tighten it, e.g. for performance]\n"
        "\t--annotation, an hg38 BED annotation file (plain or bgzipped, fourth column = "
        "feature name -- e.g. Annotations/dhs+encode_screenv4+gencode+cosmic."
        "hg38.bed.gz) to annotate the reconciled sites with [OPTIONAL]. Adds an "
        "'Annotation' column to the combined results for every site with an hg38 "
        "coordinate (found on both haplotypes, or only one, and mappable); sites "
        "with no hg38 equivalent get none. Same file format, COSMIC licence gate "
        "and IntOGen handling as complete-search's --annotation.\n"
        "\t--gene_annotation, an hg38 BED gene annotation file (e.g. "
        "Annotations/gencode.protein_coding.bed.gz) for a NEAREST-feature "
        "lookup rather than an overlap one [OPTIONAL]. Adds "
        "Annotation_closest_gene_name, Annotation_closest_gene_ID and "
        "Annotation_closest_gene_distance_(kb) for every site with an hg38 "
        "coordinate; sites with no hg38 equivalent get none. Independent of "
        "--annotation -- either may be given alone. Needs BEDOPS "
        "(closest-features/sort-bed), the same dependency complete-search's "
        "own gene annotation already uses.\n"
        "\t--output, base output name; each haplotype's results are saved in "
        "Results/<name>_paternal and Results/<name>_maternal, and the "
        "reconciled combined report in Results/<name>_combined [REQUIRED]\n"
        "\t--thread, set number of threads to use [default: 8]\n"
        "\t--debug, debug mode (passed through to each haplotype's search)\n"
    )
    sys.exit(1)


def _check_named_dir(args: List[str], flag: str, description: str) -> str:
    """Generic version of `_check_genome` for a caller-specified flag name."""
    try:
        d = os.path.abspath(args[args.index(flag) + 1])
    except IndexError:
        error(f"Missing input for {flag}. {description} must be specified")
    if not os.path.isdir(d):
        error(f"The folder specified for {flag} does not exist")
    return d


def _check_named_file(args: List[str], flag: str, description: str) -> str:
    """Generic version of the existing file-checking helpers for a
    caller-specified flag name."""
    try:
        f = os.path.abspath(args[args.index(flag) + 1])
    except IndexError:
        error(f"Missing input for {flag}. {description} must be specified")
    if not os.path.isfile(f):
        error(f"The file specified for {flag} does not exist")
    return f


def _check_mandatory_args_assembly_search(args: List[str]) -> None:
    always = ["--guide", "--pam", "--mm", "--output"]
    if "--assembly-individual" in args:
        # the individual folder supplies the 6 genome/chain/chromAlias paths
        required = always
    else:
        required = [
            "--genome-paternal", "--genome-maternal",
            "--chain-paternal", "--chain-maternal",
            "--chrom-alias-paternal", "--chrom-alias-maternal",
        ] + always
    for flag in required:
        if flag not in args:
            error(f"{flag} is required")


def _run_haplotype_search(
    genomedir: str, guidefile: str, pamfile: str, mm: int, bDNA: int, bRNA: int,
    merge_t: int, output_name: str, thread: int, debug: bool,
    max_total_edits: int,
) -> str:
    """Runs `complete-search` for one haplotype as a subprocess, mirroring the
    pattern already established by `complete_test_crisprme()` -- a subcommand
    invoking `complete-search` as a fresh process rather than calling
    `complete_search()` in-process, which is necessary here since
    `complete_search()` derives its arguments from the module-level
    `input_args = sys.argv`, not from parameters, so it can't cleanly be
    called twice in-process with different `--genome` values. Uses the exact
    interpreter and script path running right now (rather than relying on a
    bare `crisprme.py` being on PATH, as `complete_test.py` does) since this
    is a new, not-yet-installed subcommand. Output streams straight to the
    terminal rather than being captured, also matching
    `complete_test_crisprme()` -- the real per-step pipeline logs are
    written to `Results/<output_name>/log_verbose.txt`/`log_error.txt`
    regardless of how this outer process's own stdout/stderr are handled, so
    capturing them here bought no real diagnostic value while hiding all
    progress output during what can be a multi-hour run.

    Args:
        genomedir: The folder the haplotype is searched with, its
            `haplotype_genome_view` (named after the haplotype, so the search
            builds and reuses that haplotype's own index).
        max_total_edits: The resolved total-edits cap to pass through as
            `complete-search`'s own `--max-total-edits` -- computed once by
            `assembly_search()` (an explicit `--max-total-edits` override if
            given, else `mm+bDNA+bRNA`; see its own comment for why the
            latter differs from `complete-search`'s bare default of 6).

    Returns:
        The absolute path to the haplotype's `complete-search` output folder.
    """
    python_exe = sys.executable
    crisprme_script = os.path.abspath(__file__)
    debug_flag = "--debug" if debug else ""
    # assembly-search reconciles from the integrated_results.tsv ONLY (PR #49:
    # load_crisprme_predictions no longer reads the alternative-alignments file --
    # integrated_results already has one row per real cluster), so the per-haplotype
    # complete-search runs LEAN (no --alt-alignments) like any other population search.
    cmd = (
        f"{python_exe} {crisprme_script} complete-search --genome {genomedir} "
        f"--guide {guidefile} --pam {pamfile} --mm {mm} --bDNA {bDNA} --bRNA {bRNA} "
        f"--merge {merge_t} --max-total-edits {max_total_edits} "
        f"--output {output_name} --thread {thread} {debug_flag}"
    )
    output_folder = os.path.join(current_working_directory, CRISPRMEDIRS[1], output_name)
    # The search reuses any index named after this genome: first drop one built
    # from another folder, or before this folder's FASTA files changed, then
    # record which genome each index it built holds.
    try:
        present = clear_stale_haplotype_indexes(current_working_directory, genomedir)
    except OSError as e:
        error(
            f"An index of {os.path.basename(genomedir)} under genome_library/ holds "
            f"another genome and could not be removed ({e}). Remove it and run again."
        )
    # Which genome the search reads, as it begins: its result records it once it ends,
    # and a later run reuses the result only while the genome is still that one
    # (haplotype_source_matches; none recorded, it searches again)
    try:
        source = haplotype_genome_source(current_working_directory, genomedir)
    except OSError:
        source = None
    try:
        code = subprocess.call(cmd, shell=True, cwd=current_working_directory)
    finally:
        stamp_built_haplotype_indexes(current_working_directory, genomedir, present)
    if code != 0:
        # its complete-search has said why above, and a traceback would only bury it;
        # the web's assembly job reads this "Error: " line as the job's failure
        error(
            f"Haplotype search failed for --output {output_name}! See "
            f"{os.path.join(output_folder, 'log_error.txt')} for details"
        )
    record_haplotype_source(output_folder, source)
    return output_folder


# Why a finished haplotype result of the same search parameters is searched again
# (haplotype_source_matches)
_CHANGED_HAPLOTYPE = ("results of the haplotype's FASTA files before they changed, or of a "
                      "search that recorded no genome (CRISPRme 2.8.1 or earlier)")


def assembly_search() -> None:
    """Searches a personal diploid genome assembly (two haplotypes) for
    off-targets and reconciles predictions across both, mapped to hg38.

    No `--vcf` is used or accepted: each haplotype assembly already is the
    individual's genome, so there's nothing to infer from population data.
    Each haplotype is searched independently via `complete-search`
    (`_run_haplotype_search`), then predictions are reconciled via
    `assembly_reconcile.reconcile_haplotypes` -- see that module for the
    reconciliation algorithm and the real-data validation behind it.
    """
    args = input_args[2:]
    if "--help" in args or not args:
        _show_help(print_help_assembly_search, "--help" in args)
    check_crisprme_dirtree()
    _check_mandatory_args_assembly_search(args)
    check_liftover_available()
    check_impg_available()

    # A registered personal assembly (Assemblies/<individual>/ + metadata.json)
    # supplies all 6 genome/chain/chromAlias paths from its metadata, so the
    # user need only name the individual -- the same folder+metadata layout the
    # web form and download_hprc_assembly.py use. The 6 explicit flags remain
    # available (and still work with the legacy flat layout).
    individual = None
    if "--assembly-individual" in args:
        try:
            individual = args[args.index("--assembly-individual") + 1]
        except IndexError:
            error("Missing input for --assembly-individual. An individual name must be specified")

    if individual:
        resolved = personal_assembly.resolve(current_working_directory, individual)
        if resolved is None:
            error(
                f"No personal assembly named {individual!r} found under "
                f"{personal_assembly.ASSEMBLIES_DIR}/. Fetch one with "
                "download_hprc_assembly.py, or register it via the web Data Manager."
            )
        if not resolved["complete"]:
            error(
                f"Personal assembly {individual!r} is incomplete -- it needs both "
                "paternal and maternal genome + chain + chromAlias files. "
                "Re-fetch or complete it before searching."
            )

        def _abs(rel: str) -> str:
            return os.path.join(current_working_directory, rel)

        genome_paternal = _abs(resolved["paternal"]["genome_path"])
        genome_maternal = _abs(resolved["maternal"]["genome_path"])
        chain_paternal = _abs(resolved["paternal"]["chain_path"])
        chain_maternal = _abs(resolved["maternal"]["chain_path"])
        chrom_alias_paternal = _abs(resolved["paternal"]["chromalias_path"])
        chrom_alias_maternal = _abs(resolved["maternal"]["chromalias_path"])
        print(f"Resolved personal assembly {individual!r} -> {resolved['root']}/")
    else:
        genome_paternal = _check_named_dir(args, "--genome-paternal", "Paternal genome folder")
        genome_maternal = _check_named_dir(args, "--genome-maternal", "Maternal genome folder")
        chain_paternal = _check_named_file(args, "--chain-paternal", "Paternal liftOver chain file")
        chain_maternal = _check_named_file(args, "--chain-maternal", "Maternal liftOver chain file")
        chrom_alias_paternal = _check_named_file(args, "--chrom-alias-paternal", "Paternal chromAlias file")
        chrom_alias_maternal = _check_named_file(args, "--chrom-alias-maternal", "Maternal chromAlias file")
    guidefile = _check_guide(args, True)
    pamfile = _check_pam(args)
    mm = _check_mm(args)
    bDNA = _check_bdna(args, "--bDNA" in args)
    bRNA = _check_brna(args, "--bRNA" in args)
    # The default budget, as complete-search's and the web's (its Personal assembly tab takes
    # the form's 1 + 1): given neither --bDNA nor --bRNA, one bulge of each type, which each
    # haplotype's search builds its index for (up to 2.8.1 assembly-search took none)
    if "--bDNA" not in args and "--bRNA" not in args:
        bDNA = bRNA = DEFAULT_BULGES
        print(f"[assembly-search] no --bDNA/--bRNA given: {DEFAULT_BULGES} bulge(s) of each type, "
              f"the default budget (--bDNA 0 --bRNA 0 for none).", flush=True)
    merge_t = _check_merge(args, "--merge" in args)
    thread = _check_threads(args, "--thread" in args)
    debug = "--debug" in args
    # Optional hg38 annotation of the reconciled sites, applied once after
    # reconciliation (see assembly_annotate.py). Goes through the same
    # validation/licence-gate/IntOGen-merge/sort as complete-search's own
    # --annotation; not passed to the per-haplotype searches, whose
    # coordinates are in each haplotype's own assembly, not hg38.
    annotationfile = _check_annotation(args, "--annotation" in args) if "--annotation" in args else None
    # Optional closest-gene annotation, also applied once after reconciliation.
    # Separate from --annotation: that is an OVERLAP query (which features is
    # this site inside?), this is a NEAREST-feature query (which gene is it
    # closest to, and how far?). Different files, either may be given alone.
    # Same flag name, validation and sorting as complete-search's.
    geneannotationfile = (
        _check_gene_annotation(args, True) if "--gene_annotation" in args else None
    )
    # --max-total-edits: same flag `complete-search` accepts, but a different
    # default when omitted. `complete-search`'s own bare default (6; it was 4
    # when this was measured to silently drop the vast majority of real
    # off-targets here) prunes every alignment over it whenever mm+bDNA+bRNA
    # is larger, so `assembly_search()` defaults to the full mm+bDNA+bRNA
    # budget instead, while still letting a user explicitly tighten (or
    # further raise) it the same way they would for `complete-search`.
    if "--max-total-edits" in args:
        try:
            max_total_edits = int(args[args.index("--max-total-edits") + 1])
        except (IndexError, ValueError):
            error("Please provide a non-negative integer for --max-total-edits")
        if max_total_edits < 0:
            error("--max-total-edits must be a non-negative integer")
    else:
        max_total_edits = mm + bDNA + bRNA

    try:
        output_base = args[args.index("--output") + 1]
    except IndexError:
        error("Missing input for --output. Output base name must be specified")

    combined_output = os.path.join(current_working_directory, CRISPRMEDIRS[1], f"{output_base}_combined")
    combined_tsv = os.path.join(combined_output, f"{output_base}_combined_hg38.tsv")
    # only guard against clobbering a previously *completed* run -- leftover
    # reconciliation intermediates (BED files) from a prior failed attempt
    # are fine to overwrite and are regenerated fresh below regardless
    if os.path.isfile(combined_tsv):
        error(
            f"{combined_tsv} already exists from a previously completed "
            "assembly-search run! Select another --output name, or delete "
            "it to re-run reconciliation."
        )
    os.makedirs(combined_output, exist_ok=True)

    paternal_output_name = f"{output_base}_paternal"
    maternal_output_name = f"{output_base}_maternal"
    paternal_output_dir = os.path.join(current_working_directory, CRISPRMEDIRS[1], paternal_output_name)
    maternal_output_dir = os.path.join(current_working_directory, CRISPRMEDIRS[1], maternal_output_name)

    # complete-search names a genome, and finds or builds its index, by the
    # genome folder's name, and a bundle keeps both haplotypes of every
    # individual in folders named "genome": searched as they are, the maternal
    # run would use the index the paternal run built. Each haplotype is searched
    # through a folder named after it instead (haplotype_genome_view). The
    # reconciliation below still reads the genome folders themselves.
    paternal_search_genome = haplotype_genome_view(current_working_directory, genome_paternal, "paternal")
    maternal_search_genome = haplotype_genome_view(current_working_directory, genome_maternal, "maternal")
    for hap, search_genome in (("Paternal", paternal_search_genome), ("Maternal", maternal_search_genome)):
        print(f"{hap} haplotype genome is searched as {os.path.basename(os.path.normpath(search_genome))}")

    # avoid re-running a multi-hour haplotype search if it already completed
    # successfully -- e.g. a retry after a failure that only affected
    # reconciliation (a chromAlias/liftOver issue, say), not the searches
    paternal_complete = haplotype_search_complete(paternal_output_dir)
    paternal_same_search = paternal_complete and haplotype_params_match(
        paternal_output_dir, paternal_search_genome, guidefile, pamfile, mm, bDNA, bRNA, merge_t,
        max_total_edits,
    )
    paternal_reusable = paternal_same_search and haplotype_source_matches(
        current_working_directory, paternal_output_dir, paternal_search_genome)
    if paternal_reusable:
        print(f"Found existing completed paternal search results at Results/{paternal_output_name}, reusing (not re-running)")
        paternal_results = paternal_output_dir
    else:
        if paternal_complete:
            clean_incomplete_haplotype_output(
                paternal_output_dir,
                reason=(_CHANGED_HAPLOTYPE if paternal_same_search
                        else "results built with different search parameters"),
            )
        else:
            clean_incomplete_haplotype_output(paternal_output_dir)
        print(f"Running paternal haplotype search -> Results/{paternal_output_name}")
        paternal_results = _run_haplotype_search(
            paternal_search_genome, guidefile, pamfile, mm, bDNA, bRNA, merge_t,
            paternal_output_name, thread, debug, max_total_edits,
        )

    maternal_complete = haplotype_search_complete(maternal_output_dir)
    maternal_same_search = maternal_complete and haplotype_params_match(
        maternal_output_dir, maternal_search_genome, guidefile, pamfile, mm, bDNA, bRNA, merge_t,
        max_total_edits,
    )
    maternal_reusable = maternal_same_search and haplotype_source_matches(
        current_working_directory, maternal_output_dir, maternal_search_genome)
    if maternal_reusable:
        print(f"Found existing completed maternal search results at Results/{maternal_output_name}, reusing (not re-running)")
        maternal_results = maternal_output_dir
    else:
        if maternal_complete:
            clean_incomplete_haplotype_output(
                maternal_output_dir,
                reason=(_CHANGED_HAPLOTYPE if maternal_same_search
                        else "results built with different search parameters"),
            )
        else:
            clean_incomplete_haplotype_output(maternal_output_dir)
        print(f"Running maternal haplotype search -> Results/{maternal_output_name}")
        maternal_results = _run_haplotype_search(
            maternal_search_genome, guidefile, pamfile, mm, bDNA, bRNA, merge_t,
            maternal_output_name, thread, debug, max_total_edits,
        )

    # Written here (not left to the web layer, which only did this for its
    # own submitted jobs) so a CLI-only assembly-search run is just as
    # recognizable/renderable by the web UI as one launched from the web
    # form -- mirrors complete_search()'s own unconditional .Params.txt
    # write. See write_combined_params_file()'s docstring for the gap this
    # closes.
    write_combined_params_file(
        combined_output, output_base, genome_paternal, genome_maternal,
        chain_paternal, chain_maternal, chrom_alias_paternal, chrom_alias_maternal,
        paternal_results, mm, bDNA, bRNA,
    )
    # Same gap, same fix, for the guide list -- see
    # write_combined_guides_file()'s docstring.
    write_combined_guides_file(combined_output, guidefile)

    print("Reconciling paternal and maternal predictions against hg38...")
    haplotypes = {
        "paternal": {
            "chrom_alias_file": chrom_alias_paternal,
            "chain_file": chain_paternal,
            "results_dir": paternal_results,
            "genome_dir": genome_paternal,
        },
        "maternal": {
            "chrom_alias_file": chrom_alias_maternal,
            "chain_file": chain_maternal,
            "results_dir": maternal_results,
            "genome_dir": genome_maternal,
        },
    }
    # #53 impg/minimap2 direct haplotype reconciliation (cached, threaded)...
    alignment_cache_root = os.path.join(current_working_directory, HAPLOTYPE_ALIGNMENTS_DIRNAME)
    combined, summary = reconcile_haplotypes(
        haplotypes, combined_output, merge_bp=merge_t,
        alignment_cache_root=alignment_cache_root, threads=thread,
    )
    # ...then #55 optional hg38 annotation of the reconciled sites.
    if not annotationfile:
        print("Note: no --annotation given -- results will not include an Annotation column.")
    if annotationfile:
        # A failed annotation must not throw away a finished multi-hour
        # two-haplotype search -- the un-annotated results are still complete.
        print("Annotating reconciled sites (hg38)...")
        try:
            combined = add_annotation_column(combined, annotationfile)
        except Exception as e:
            print(f"Warning: hg38 annotation failed ({e}) -- results are written without an Annotation column.")
    if geneannotationfile:
        # AFTER the overlap annotation, so the "intergenic" fallback can see
        # whether this site overlapped a gencode feature. Same
        # a-finished-search-is-still-valuable guard as above.
        print("Annotating closest gene (hg38)...")
        try:
            combined = add_closest_gene_columns(combined, geneannotationfile)
        except Exception as e:
            print(f"Warning: closest-gene annotation failed ({e}) -- results are written without the closest-gene columns.")
    combined.to_csv(combined_tsv, sep="\t", index=False)

    print(f"Reconciliation complete. Wrote {combined_tsv}")
    for category, count in summary.items():
        print(f"  {category}: {count}")

    # Combined report zip: built here (not web-only) so a terminal user gets
    # it too, same as the two per-haplotype report.zips already do (each
    # built automatically by that haplotype's own underlying complete-search
    # run). Skips cleanly, not an error, if a haplotype report isn't there
    # yet (e.g. generate_report.py disabled for that run).
    paternal_zip = os.path.join(paternal_results, f"{paternal_output_name}_report.zip")
    maternal_zip = os.path.join(maternal_results, f"{maternal_output_name}_report.zip")
    try:
        combined_zip = build_combined_report(
            combined_output, output_base, combined_tsv, summary, paternal_zip, maternal_zip
        )
        print(f"Combined report written to {combined_zip}")
    except OSError as e:
        print(f"Warning: could not build the combined report ({e}) -- per-haplotype reports are unaffected.")


def target_integration():
    if "--help" in input_args:
        print(
            "This is the automated integration process that process the final result file to generate a usable target panel."
        )
        print("These are the flags that must be used in order to run this function:")
        print(
            "\t--targets, used to specify the final result file to use in the panel creation process"
        )
        print(
            "\t--empirical_data, used to specify the file that contains empirical data provided by the user to assess in-silico targets"
        )
        print("\t--output, used to specify the output folder for the results")
        exit(0)

    if "--targets" not in input_args:
        print("--targets must be contained in the input")
        exit(1)
    else:
        try:
            target_file = os.path.abspath(input_args[input_args.index("--targets") + 1])
        except IndexError:
            print("Please input some parameter for flag --targets")
            exit(1)
        if not os.path.isfile(target_file):
            print("The file specified for --target_file does not exist")
            exit(1)

    # if "--vcf_dir" not in input_args:
    #     print("--vcf_dir non in input, multi-variant haplotype will not be calculated")
    #     vcf_dir = script_path+'vuota/'
    #     # exit(1)
    # else:
    #     try:
    #         vcf_dir = os.path.abspath(
    #             input_args[input_args.index("--vcf_dir")+1])
    #     except IndexError:
    #         print("Please input some parameter for flag --vcf_dir")
    #         exit(1)
    #     if not os.path.isdir(vcf_dir):
    #         print("The folder specified for --vcf_dir does not exist")
    #         exit(1)

    # if "--genome_version" not in input_args:
    #     print("--genome_version must be contained in the input")
    #     exit(1)
    # else:
    #     try:
    #         genome_version = input_args[input_args.index(
    #             "--genome_version")+1]
    #     except IndexError:
    #         print("Please input some parameter for flag --genome")
    #         exit(1)

    # if "--guide" not in input_args:
    #     guidefile = script_path+'vuoto.txt'
    #     # print("--guide must be contained in the input")
    #     # exit(1)
    # else:
    #     try:
    #         guidefile = os.path.abspath(
    #             input_args[input_args.index("--guide")+1])
    #     except IndexError:
    #         print("Please input some parameter for flag --guide")
    #         exit(1)
    #     if not os.path.isfile(guidefile):
    #         print("The file specified for --guide does not exist")
    #         exit(1)

    if "--empirical_data" not in input_args:
        print("--empirical_data not in input, proceeding without empirical data")
        empiricalfile = script_path + "vuoto.txt"
        # exit(1)
    else:
        try:
            empiricalfile = os.path.abspath(
                input_args[input_args.index("--empirical_data") + 1]
            )
        except IndexError:
            print("Please input some parameter for flag --empirical_data")
            exit(1)
        if not os.path.isfile(empiricalfile):
            print("The file specified for --empirical_data does not exist")
            exit(1)

    # if "--gencode" not in input_args:
    #     print("--gencode must be contained in the input")
    #     exit(1)
    # else:
    #     try:
    #         gencode_file = os.path.abspath(
    #             input_args[input_args.index("--gencode")+1])
    #     except IndexError:
    #         print("Please input some parameter for flag --gencode")
    #         exit(1)
    #     if not os.path.isfile(gencode_file):
    #         print("The file specified for --gencode does not exist")
    #         exit(1)

    if "--output" not in input_args:
        print("--output must be contained in the input")
        exit(1)
    else:
        try:
            outputfolder = os.path.abspath(input_args[input_args.index("--output") + 1])
        except IndexError:
            print("Please input some parameter for flag --output")
            exit(1)
        if not os.path.isdir(outputfolder):
            print("The folder specified for --output does not exist")
            exit(1)

    os.system(
        f"{script_path}./empirical_integrator.py {target_file} {empiricalfile} {outputfolder}"
    )


def print_help_gnomad_converter():
    """
    Prints the help information for the gnomAD converter functionality, providing
    details on the conversion process from gnomAD VCFs to VCFs compatible with
    CRISPRme. It outlines the options available for specifying directories,
    sample IDs, variant filtering, multiallelic site handling, and thread usage
    during the conversion process.

    Raises:
        SystemExit: If the help information is displayed to guide users on using
        the gnomAD converter functionality.
    """

    # functionality description
    sys.stderr.write(
        "The gnomAD converter functionality simplifies the conversion process "
        "of gnomAD VCFs (v3.1, v4.0, and v4.1 (incl. joint VCFs)) into VCFs supported by CRISPRme. "
        "It ensures a seamless transition while maintaining compatibility with "
        "CRISPRme's requirements, focusing on the structure and content of "
        "precomputed sample IDs file \n\n"
    )
    # options
    sys.stderr.write(
        "Options:\n"
        "\t--gnomAD_VCFdir, specifies the directory containing gnomAD VCFs. "
        "Files must have the BGZ extension\n"
        "\t--samplesID, specifies the precomputed sample IDs file necessary "
        "for incorporating population-specific information into the output "
        "VCFs\n"
        "\t--joint, optional flag to specify the input GnomAD VCF contain joint "
        "allele frequencies\n"
        "\t--keep, optional flag to retain all variants, regardless of their "
        "filter flag. By default, variants with a filter flag different from "
        "PASS are discarded\n"
        "\t--multiallelic, optional flag to join the SNP records of one position "
        "into one line listing their ALTs, and its indel records into another "
        "(bcftools norm -m+). The converter writes unphased genotypes, so a "
        "population with two joined ALTs gets one such as 1/2. CRISPRme reads each "
        "ALT of such a line with its own carriers, without phase, and gives each "
        "ALT the line's first ID (rs1 of rs1;rs2). By default each record keeps one "
        "ALT and its own ID, as the published panels are built\n"
        "\t--threads, used to set the number of threads used in the conversion "
        "process [default 8]\n"
    )
    sys.exit(1)


def gnomAD_converter():
    """
    Runs the gnomAD converter functionality based on specified arguments, converting
    gnomAD VCF files into formats compatible with CRISPRme.

    Raises:
        ValueError: If mandatory arguments are missing or have incorrect values.
        FileExistsError: If the specified gnomAD VCF directory cannot be located.
        FileNotFoundError: If the specified sample IDs file cannot be found.
        subprocess.SubprocessError: If an error occurs during the gnomAD VCF
            conversion process.
    """

    args = input_args[2:]  # recover gnomAD converter args
    if "--help" in args or not args:  # print help
        _show_help(print_help_gnomad_converter, "--help" in args)
        sys.exit(1)
    if "--gnomAD_VCFdir" not in args:
        raise ValueError(
            "--gnomAD_VCFdir is a mandatory argument required for the conversion "
            "process. Please specify the directory containing gnomAD VCFs using "
            "this option\n"
        )
    if "--samplesID" not in args:
        raise ValueError(
            "--samplesID is a mandatory argument required for the conversion "
            "process. Please specify the sample IDs file this option\n"
        )
    # read gnomAD directory arg
    try:
        gnomad_dir = args[args.index("--gnomAD_VCFdir") + 1]
        if gnomad_dir.startswith("--"):
            raise ValueError("Please input some parameter for flag --gnomAD_VCFdir\n")
        gnomad_dir = os.path.abspath(gnomad_dir)  # first sanity check passed
        if not os.path.isdir(gnomad_dir):
            raise FileExistsError(f"Unable to locate {gnomad_dir}")
    except IndexError as e:
        raise ValueError(
            "Please input some parameter for flag --gnomAD_VCFdir\n"
        ) from e
    # read samples ids arg
    try:
        samples_ids = args[args.index("--samplesID") + 1]
        if samples_ids.startswith("--"):
            raise ValueError("Please input some parameter for flag --samplesID")
        samples_ids = os.path.abspath(samples_ids)  # first sanity check passed
        if not os.path.isfile(samples_ids):
            raise FileNotFoundError(f"Unable to locate {samples_ids}")
    except IndexError as e:
        raise ValueError("Please input some parameter for flag --samplesID") from e
    # read joint gnomad vcf files
    joint = "--joint" in args
    # read keep arg
    keep = "--keep" in args  # keep all variants regardless of filter label
    # read multiallelic arg
    multiallelic = "--multiallelic" in args  # merge variants in multiallelic sites
    # read threads arg
    threads = 8
    if "--threads" in args:
        try:
            threads = int(args[args.index("--threads") + 1])
            if threads <= 0:
                raise ValueError(f"Forbidden number of threads ({threads})")
        except IndexError as e:
            raise ValueError("Missing or forbidden threads value") from e
    # read vcf filter pass values arg
    vcf_filter_pass_values = "PASS,."
    if "--vcf-filter-pass-values" in args:
        try:
            vcf_filter_pass_values = args[args.index("--vcf-filter-pass-values") + 1]
            if vcf_filter_pass_values.startswith("--"):
                raise ValueError("Please input a value for flag --vcf-filter-pass-values")
        except IndexError as e:
            raise ValueError("Missing input for --vcf-filter-pass-values") from e
    # run gnom AD converter
    gnomad_converter_script = os.path.join(script_path, "convert_gnomAD_vcfs.py")
    cmd = (
        f"python {gnomad_converter_script} {gnomad_dir} {samples_ids} {joint} "
        f"{keep} {multiallelic} {threads} {vcf_filter_pass_values}"
    )
    code = subprocess.call(cmd, shell=True)
    if code != 0:
        raise subprocess.SubprocessError(
            f"An error occurred while converting gnomAD VCFs in {gnomad_dir}"
        )


def personal_card():
    if "--help" in input_args:
        print(
            "This is the personal card generator that creates a files with all the private targets for the input sample"
        )
        print("These are the flags that must be used in order to run this function:")
        print(
            "\t--result_dir, directory containing the result from which extract the targets to generate the card"
        )
        print(
            "\t--guide_seq, sequence of the guide to use in order to exctract the targets"
        )
        print("\t--sample_id, ID of the sample to use in order to generate the card")
        exit(0)

    if "--result_dir" not in input_args:
        print("--result_dir not in input, please input a result directory")
        exit(1)
    else:
        try:
            result_dir = os.path.abspath(
                input_args[input_args.index("--result_dir") + 1]
            )
        except IndexError:
            print("Please input some parameter for flag --result_dir")
            exit(1)
        if not os.path.isdir(result_dir):
            print("The folder specified for --result_dir does not exist")
            exit(1)

    if "--guide_seq" not in input_args:
        print(
            "--guide_seq must be contained in the input, e.g. CTAACAGTTGCTTTTATCACNNN"
        )
        exit(1)
    else:
        try:
            guide = input_args[input_args.index("--guide_seq") + 1]
        except IndexError:
            print("Please input some parameter for flag --guide_seq")
            exit(1)
    if "--sample_id" not in input_args:
        print("--sample_id must be contained in the input, e.g. HG00001")
        exit(1)
    else:
        try:
            sample_id = input_args[input_args.index("--sample_id") + 1]
        except IndexError:
            print("Please input some parameter for flag --sample_id")
            exit(1)

    os.system(
        script_path
        + "./generate_sample_card.py "
        + result_dir
        + " "
        + guide
        + " "
        + sample_id
        + " "
        + script_path
    )

def print_help_web_interface():
    # functionality description
    sys.stderr.write(
        "This function starts a local server to use the web interface.\n"
        "Open your browser at http://127.0.0.1:8080 (or at the port --port gives)\n"
    )
    # options
    sys.stderr.write(
        "Options:\n"
        "\t--port, the port the server listens on [default: 8080]: another, where 8080 is "
        "taken (a shared node, a second server)\n"
        "\t--debug, debug mode\n"
    )
    sys.exit(1)


def web_interface():
    args = input_args[2:]
    if "--help" in args or len(input_args) < 2:  # print help and exit
        _show_help(print_help_web_interface, "--help" in args)
    # resolve index.py relative to this script's location
    # regardless of conda/source install layout
    index_script = os.path.join(corrected_web_path, "index.py")
    # --port: the server listened on 8080 alone, so where another holds it (a shared node)
    # an Apptainer or source install could not start it; Docker remaps it with -p (C19)
    port = "8080"
    if "--port" in args:
        at = args.index("--port") + 1
        port = args[at] if at < len(args) else ""
        if not (port.isdigit() and 1 <= int(port) <= 65535):
            error("--port takes the number of a port, from 1 to 65535, as in --port 8090")
        os.environ["CRISPRME_PORT"] = port  # (the server's app reads it: app.PORTLOCAL)
    if not os.path.isfile(index_script):
        sys.stderr.write(
            f"Error: Cannot find index.py at {index_script}\n"
            "The web interface requires index.py to be co-located with crisprme.py.\n"
        )
        sys.exit(1)
    try: 
        subprocess.run([sys.executable, index_script], check=True)
    except subprocess.CalledProcessError as e:
        sys.stderr.write(
            f"\nWeb interface exited with error code {e.returncode}.\n"
            "Check above for traceback. Common causes:\n"
            "  - Missing dependencies: pip install dash flask flask-caching "
            "dash-bootstrap-components\n"
            f"  - Port {port} already in use: lsof -i :{port} (or --port <another>)\n"
        )
        sys.exit(e.returncode)
    except FileNotFoundError:
        sys.stderr.write(f"Error: Python interpreter not found at {sys.executable}\n")
        sys.exit(1)
    except KeyboardInterrupt:
        sys.stderr.write("\nWeb interface stopped\n")
        sys.exit(0)


def crisprme_version():
    if len(input_args) != 2:
        sys.stderr.write("Wrong number of arguments for crisprme.py version\n")
        sys.exit(1)
    sys.stdout.write(f"v{__version__}\n")


def print_help_generate_report() -> None:
    """Prints detailed help for the generate-report functionality."""
    sys.stderr.write(
        "The generate-report functionality builds a SELF-CONTAINED, easily "
        "shareable report for a completed CRISPRme run. It produces a single "
        "ZIP (<jobid>_report.zip) bundling report.html (offline, no external "
        "dependencies -- plots embedded as base64 PNG, the top-1000 off-target "
        "table inline, CSS inline), the top-1000 and top-100 validation-panel "
        "tables, and the non-empty per-tier curated TSVs, which the HTML links to "
        "with a relative href (with --report-full, the complete "
        "integrated_results.tsv.gz too; below). It is "
        "a portable digest of the full interactive "
        "website result, aimed at sharing off-target predictions (e.g. to "
        "design a targeted-NGS / rhAMP-Seq confirmation panel).\n"
    )
    sys.stderr.write(
        "Options:\n"
        "\t--result-dir, a CRISPRme result folder (Results/<jobid>). The "
        "integrated_results TSV, .Params.txt, .version.txt and the default "
        "output location are resolved from here [REQUIRED unless "
        "--integrated-results is given]\n"
        "\t--integrated-results, an explicit integrated_results TSV (.tsv or "
        ".tsv.gz) to report on [OPTIONAL]\n"
        "\t--samplesID-dir, directory of samplesID files used for the "
        "superpopulation breakdown plot; auto-detected near the install when "
        "omitted [OPTIONAL]\n"
        "\t--output, output ZIP path [default: "
        "<result-dir>/<jobid>_report.zip]\n"
        "\t--no-maf, drop the MAF column entirely from the report and all "
        "exported tables (use when a run's allele frequencies are not yet "
        "finalized and a MAF column would mislead) [OPTIONAL]\n"
        "\t--report-full, also bundle the heavy full-data files (the complete raw "
        "integrated_results.tsv.gz, the full snp_snp_cooc and the high-variant-density "
        "regions near the top-ranked sites, gzipped, and the variant_created table) into "
        "the ZIP. Default OFF -> a slim, shareable report; their data remains in the "
        "result directory regardless (the variant-created sites as rows of the "
        "integrated results) [OPTIONAL]\n"
    )
    sys.exit(1)


def generate_report() -> None:
    """Standalone entry point for the shareable-report generator.

    Delegates to PostProcess/generate_report.build_report so the same command
    (re)generates the shareable ZIP for both CLI and website runs (their
    Results/<jobid> folders are identical).
    """
    args = input_args[2:]
    if "--help" in args:
        _show_help(print_help_generate_report, True)

    def _opt(*names):
        for name in names:
            if name in args:
                idx = args.index(name)
                if idx + 1 < len(args):
                    return args[idx + 1]
                sys.stderr.write(f"ERROR! Missing value for {name}\n")
                print_help_generate_report()
        return None

    result_dir = _opt("--result-dir")
    integrated_results = _opt("--integrated-results")
    samplesid_dir = _opt("--samplesID-dir")
    output = _opt("--output", "--out")
    # boolean flag: drop the MAF column entirely (use when a run's allele
    # frequencies are not finalized). Parsed here because _opt only handles
    # value-flags; without this the documented CLI silently ignored --no-maf.
    drop_maf = "--no-maf" in args
    # boolean flag: bundle the heavy full-data layer (the complete raw
    # integrated_results.tsv.gz, the full snp_snp_cooc, variant_created, and the
    # high-variant-density regions) into the report ZIP. Default OFF -> the report
    # is the slim, shareable layer (report.html + curated top-1000 + validation
    # panel + small per-tier/co-occurrence subsets); the heavy files always stay in
    # the result directory regardless, so --report-full just bundles them too.
    report_full = "--report-full" in args

    if not result_dir and not integrated_results:
        sys.stderr.write(
            "ERROR! generate-report requires --result-dir or "
            "--integrated-results\n\n"
        )
        print_help_generate_report()

    # import lazily so the rest of the CLI never pays the matplotlib import cost
    sys.path.insert(0, os.path.join(script_path, "PostProcess"))
    import generate_report as _report_module

    # A folder with no integrated results ended on a FileNotFoundError traceback: a search
    # that found no off-target writes none, and an assembly-search's combined folder holds
    # the combined report it wrote, not results of its own (OF-12)
    if result_dir and not integrated_results and _report_module.resolve_integrated_tsv(
            result_dir) is None:
        if os.path.basename(os.path.normpath(result_dir)).endswith("_combined"):
            error(
                f"{result_dir} is an assembly-search's combined folder: assembly-search writes "
                f"its report there itself (<output>_combined_report.zip). Run generate-report "
                f"on a haplotype's folder (<output>_paternal or <output>_maternal) for one of "
                f"theirs."
            )
        error(
            f"{result_dir} holds no integrated results (*integrated_results.tsv), so there is "
            f"nothing to report: a search that found no off-target writes none (its log.txt "
            f"says 'No off-targets found'), and one that failed or is running has none yet."
        )
    out = _report_module.build_report(
        result_dir=result_dir,
        integrated_tsv=integrated_results,
        out_zip=output,
        samplesid_dir=samplesid_dir,
        drop_maf=drop_maf,
        report_full=report_full,
    )
    sys.stdout.write(f"Report written: {out}\n")


def print_help_complete_test():
    """
    Prints the help information for executing comprehensive testing of the
    complete-search functionality provided by CRISPRme.

    Raises:
        SystemExit: If the help information is displayed to guide users on
            executing comprehensive testing.
    """

    # write intro message to stdout
    sys.stderr.write(
        "Execute comprehensive testing for complete-search functionality "
        "provided by CRISPRme\n\n"
    )
    # list functionality options
    sys.stderr.write(
        "Options:\n"
        "\t--chrom, the chromosome to test, e.g. chr22 [default: all]. The "
        "prebuilt-index smoke searches only that chromosome of the index's genome, and "
        "refuses one the genome or the index lacks, naming those it has; with all it "
        "searches every chromosome, which with a variant index such as "
        "20-NRR_3_hg38+hg38_HGDP1kGP is a genome-wide variant search needing 64 GB+ of "
        "RAM. The benchmark mode downloads and tests that chromosome\n"
        "\t--vcf_dataset, variant dataset for the LEGACY build-from-source test "
        "(the benchmark mode: it builds small test indexes from raw VCFs for "
        "validate-test, and runs only with CRISPRME_ALLOW_ONDEMAND_BUILD=1 set; this "
        "flag does not select it): 1000G | HGDP | 1000G+HGDP = 1000 Genomes "
        "2019 (phased) and/or HGDP 2019 -- a build-pipeline test panel, NOT the "
        "shipped re-phased HGDP1kGP default and NOT the retired "
        "NRG_3_hg38+hg38_1000G2021_HGDP index [default: 1000G]. Without "
        "CRISPRME_ALLOW_ONDEMAND_BUILD, complete-test instead runs the example guide against "
        "whichever index you downloaded (recommended: 20-NRR_3_hg38+hg38_HGDP1kGP) -- "
        "the prebuilt-index smoke test. The self-test, as CI runs it: "
        "CRISPRME_ALLOW_ONDEMAND_BUILD=1 crisprme.py complete-test "
        "--chrom chr22 --vcf_dataset 1000G, then crisprme.py validate-test --chrom chr22.\n"
        "\t--thread, number of threads.\n"
        "\t--debug, debug mode.\n"
    )
    sys.exit(1)


def complete_test_crisprme():
    """
    Executes comprehensive testing for the complete-search functionality provided
    by CRISPRme based on specified arguments.

    Raises:
        SystemExit: With status 1 if the CRISPRme test fails (2 for a --chrom the
            genome or the index lacks, the results of an earlier run in the way, or no
            prebuilt index, or no genome of it, to search), having said why on stderr.
    """

    if "--help" in input_args or len(input_args) < 3:
        _show_help(print_help_complete_test, "--help" in input_args)
    # AFTER the help, for the same reason as complete-search: answering a question
    # needs no RAM, and the warning landed on the stderr of every --help.
    warn_low_memory()  # non-fatal low-memory warning (Docker Desktop, etc.)
    chrom = "all"
    if "--chrom" in input_args:  # individual chrom to test
        try:
            chrom = input_args[input_args.index("--chrom") + 1]
            if chrom.startswith("--"):
                sys.stderr.write("Please input some parameter for flag --chrom\n")
                sys.exit(1)
        except IndexError:
            sys.stderr.write("Please input some parameter for flag --chrom\n")
            sys.exit(1)
    vcf_dataset = "1000G"
    if "--vcf_dataset" in input_args:  # specified variant dataset
        try:
            vcf_dataset = input_args[input_args.index("--vcf_dataset") + 1]
            if vcf_dataset.startswith("--"):
                sys.stderr.write("Please input some parameter for flag --vcf_dataset\n")
                sys.exit(1)
        except IndexError:
            sys.stderr.write("Please input some parameter for flag --vcf_dataset\n")
            sys.exit(1)
    threads = 4
    if "--thread" in input_args:  # number of threads to use during test
        try:
            threads = input_args[input_args.index("--thread") + 1]
            if threads.startswith("--"):
                sys.stderr.write("Please input some parameter for flag --thread\n")
                sys.exit(1)
        except IndexError:
            sys.stderr.write("Please input some value for flag --thread\n")
            sys.exit(1)
    debug = "--debug" in input_args  # run local or via conda/Docker
    if "--vcf_dataset" in input_args and not os.environ.get("CRISPRME_ALLOW_ONDEMAND_BUILD"):
        # --vcf_dataset is the benchmark mode's, which CRISPRME_ALLOW_ONDEMAND_BUILD alone
        # selects: without it, the prebuilt-index smoke runs, which ignores it. Set on the
        # host in front of `docker run`, the variable never reaches the container.
        print(
            "NOTE [complete-test]: --vcf_dataset is for the benchmark mode, whose output "
            "validate-test checks, and that mode runs only with "
            "CRISPRME_ALLOW_ONDEMAND_BUILD=1 set (Docker: pass it with -e, as in docker run "
            "-e CRISPRME_ALLOW_ONDEMAND_BUILD=1 ...). It is not set "
            "here, so complete-test runs the example guide against a prebuilt index "
            "instead.",
            flush=True,
        )
    # begin crisprme test
    script_test = os.path.join(script_path, "complete_test.py")
    code = subprocess.call(
        f"python {script_test} {chrom} {vcf_dataset} {threads} {debug}", shell=True
    )
    if code == 2:
        # complete_test.py refused --chrom, a chromosome the genome or the index lacks, or
        # to run over the results of an earlier run, or found no prebuilt index (or no
        # genome of it) to search, and said so before searching; a traceback would only
        # bury it
        sys.exit(2)
    if code != 0:
        # complete_test.py, or the search it ran, has said why above; a traceback would
        # only bury it. The search's error log is named where one was written: a search
        # refused before it starts writes none, and the benchmark mode writes one per
        # benchmark, in Results/crisprme-test-out_<name>. Only this mode's folders are
        # this run's: complete_test.py refuses to start over an earlier run's of the
        # same mode, not over the other mode's.
        from glob import glob as _glob

        folders = ("crisprme-test-out_*" if os.environ.get("CRISPRME_ALLOW_ONDEMAND_BUILD")
                   else "crisprme-test-out")
        logs = [p for p in sorted(_glob(os.path.join(CRISPRMEDIRS[1], folders,
                                                     "log_error.txt")))
                if os.path.getsize(p)]
        sys.stderr.write(
            "\nCRISPRme complete test encountered an error: "
            + (f"see {' and '.join(logs)} for details\n" if logs else "see the messages above\n")
        )
        sys.exit(1)
    
def print_help_validate_test() -> None:
    """
    Prints the help information for validating off-target sites produced by the
    complete-test functionality in CRISPRme.

    Explains the validation requirements, describes how brute-force search and
    alignment results are compared to CRISPRme predictions, and lists the
    available command-line options.

    Raises:
        SystemExit: If the help information is displayed to guide users on
            executing the validation procedure.
    """
    # write intro message to stderr
    sys.stderr.write(
        "Validate off-target sites generated by the complete-test functionality. "
        "This functionality compares the off-targets identified by CRISPRme "
        "against results obtained via brute-force search and alignment.\n" 
        "Requirements:\n"
        "\t- The `complete-test` functionality must have been executed beforehand, "
        "in its benchmark mode and in this folder: CRISPRME_ALLOW_ONDEMAND_BUILD=1 "
        "crisprme.py complete-test --chrom chr22 --vcf_dataset 1000G\n"
        "\t- Validation is supported only when complete-test was run using "
        "1000 Genomes variant data\n\n"
    )
    # list functionality options
    sys.stderr.write(
        "Options:\n"
        "\t--chrom, Validate off-target sites on a specific chromosome "
        "(e.g., chr22); use the --chrom complete-test ran with. If not provided, "
        "the whole-genome output of a complete-test run without --chrom is validated\n"
        "\t--debug, debug mode\n"
    )
    sys.exit(1)


def validate_test():
    """
    Executes validation of off-target sites produced by the complete-test
    functionality in CRISPRme.

    Runs an external validation script to compare CRISPRme-predicted off-targets
    against reference results on a specified chromosome or across all chromosomes.

    Raises:
        SystemExit: With status 1 if the validation script returns a non-zero exit
            code, indicating that an error occurred during off-target validation.
    """
    if "--help" in input_args or len(input_args) < 2:
        _show_help(print_help_validate_test, "--help" in input_args)
    chrom = "all"
    if "--chrom" in input_args:  # individual chrom to test
        try:
            chrom = input_args[input_args.index("--chrom") + 1]
            if chrom.startswith("--"):
                sys.stderr.write("Please input some parameter for flag --chrom\n")
                sys.exit(1)
        except IndexError:
            sys.stderr.write("Please input some parameter for flag --chrom\n")
            sys.exit(1)
    # begin crisprme test
    script_validation = os.path.join(script_path, "validate.py")
    # (and this release's version: validate.py downloads the references of its own tag)
    code = subprocess.call(
        f"{sys.executable} {script_validation} {chrom} {__version__}", shell=True
    )
    if code != 0:
        # validate.py has already said why on stderr (a mismatch, or no complete-test
        # benchmark output to check); a traceback here would only bury it
        sys.exit(1)
    

def print_help_setup_database_test() -> None:
    # write intro message to stderr
    sys.stderr.write(
        "This command initializes the CRISPRme legacy database by downloading "
        "all reference genomes, variant datasets, PAM definition files, and "
        "associated resources originally distributed through the CRISPRme web "
        "server.\n\n"
        "NOTE: for most users the FASTER modern path is\n"
        "  crisprme.py download --what all\n"
        "(fetches the reference genome + annotations over HuggingFace's CDN), then\n"
        "  crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP\n"
        "for the recommended default variant index. 'setup' is the legacy "
        "from-scratch download (hundreds of GB) retained for advanced / offline "
        "builds. It takes only two files from the HuggingFace data repo "
        "(lucapinello/crisprme-data): chr22.fa, for --chrom chr22, and "
        "samplesIDs.1000G.txt. Everything else it downloads comes from UCSC, the EBI "
        "and Sanger FTP servers and the CRISPRme GitHub repository.\n\n"
        "The downloaded resources can then be reused across analyses without "
        "requiring additional downloads\n\n"
    )
    # list functionality options
    sys.stderr.write(
        "Options:\n"
        "\t--path, Path to the directory where the legacy database and "
        "associated resources will be installed "
        "[default: current working directory]\n"
        "\t--chrom, download data for the specified chromsome only "
        "(e.g., chr22) [default: all]\n"
        "\t--force, force data download even if the database is already present "
        "[default: do not force]\n"
        "\t--debug, debug mode\n"
    )
    sys.exit(1)
    

def setup_database():
    """
    Setup CRISPRme legacy dataset downloading all genome, variant datasets, PAM
    files originally available in the CRISPRme website.

    Runs an external download script to retrieve the data and build the legacy 
    database.

    Raises:
        OSError: If the download script returns a non-zero exit code,
            indicating that an error occurred while setting up the legacy
            database.
    """
    if "--help" in input_args or len(input_args) < 2:
        _show_help(print_help_setup_database_test, "--help" in input_args)
    working_dir = os.path.abspath(os.getcwd())
    if "--path" in input_args:
        try:
            working_dir = os.path.abspath(input_args[input_args.index("--path") + 1])
            if working_dir.startswith("--"):
                raise ValueError
        except (IndexError, ValueError):
            sys.stderr.write(
                "Please provide a value for --path (e.g., /path/to/my/folder)"
            )
            sys.exit(1)
    chrom = "all"
    if "--chrom" in input_args:  # individual chrom to test
        try:
            chrom = input_args[input_args.index("--chrom") + 1]
            if chrom.startswith("--"):
                raise ValueError
        except (IndexError, ValueError):
            sys.stderr.write("Please provide a value for --chrom (e.g. chr22 or all)\n")
            sys.exit(1)
    force = "--force" in input_args
    # begin crisprme test
    script_setup = os.path.join(script_path, "setup_legacy_database.py")
    try:
        # (-u: its progress lines reach a pipe or a log as they are printed, not at its end)
        subprocess.run(
            [sys.executable, "-u", script_setup, chrom, working_dir, str(force)], check=True
        )
    except subprocess.CalledProcessError as e:
        # (its own message is above it; the command fails with its status: it ended 0)
        sys.stderr.write(
                f"Legacy database setup exited with error code {e.returncode}\n"
            )
        sys.exit(e.returncode)


# HELP FUNCTION
def crisprme_help() -> None:
    """
    Prints the general help information for CRISPRme, describing each available 
    functionality.

    Outputs usage instructions, requirements for input files, and a summary of 
    all main commands to stderr, then exits the program.
    """
    # print crisprme help; describe each functionality
    sys.stderr.write(
        "Help:\n\n"
        "- ALL FASTA FILEs USED BY THE SOFTWARE MUST BE UNZIPPED AND SEPARATED BY CHROMOSOME\n"
        "- ALL VCFs USED BY THE SOFTWARE MUST BE ZIPPED (WITH BGZIP) AND SEPARATED BY CHROMOSOME\n\n"
        "Functionalities:\n\n"
        "crisprme.py complete-search\n"
        "\tPerforms genome-wide off-targets search (reference and variant, if "
        "specified), including CFD and CRISPR-Bulge analysis, and target selection\n\n"
        "crisprme.py complete-test\n"
        "\tTest the complete CRISPRme pipeline on single chromosomes or complete "
        "genomes\n\n"
        "crisprme.py build-index-only\n"
        "\tPre-builds the reusable CRISPRitz reference index for bulge-enabled "
        "searches (genome + PAM + bulges) without running a search\n\n"
        "crisprme.py download\n"
        "\tFast-downloads reference data (genome, annotations, PAMs, samples, "
        "VCFs, precomputed indexes) from a HuggingFace dataset repository\n\n"
        "crisprme.py publish-index\n"
        "\tUploads a locally built reference index to a HuggingFace dataset "
        "repository for later reuse via 'download --what index'\n\n"
        "crisprme.py assembly-search\n"
        "\tSearches a personal diploid genome assembly (two haplotypes, no VCF) "
        "and reconciles off-target predictions across both, mapped to hg38\n\n"
        "crisprme.py validate-test\n"
        "\tValidate targets obtained from complete-test by comparing them against "
        "brute-force search and alignment results\n\n"
        "crisprme.py targets-integration\n"
        "\tIntegrates in-silico targets with empirical data to generate a usable "
        "panel\n\n"
        "crisprme.py targets-scoring\n"
        "\tScores a supplied LIST of off-target sites (e.g. Cas-OFFinder output) with "
        "the CRISPRme+ CFD + CRISPR-Bulge calculations, with an optional per-site "
        "variant carrier overlay -- no genome search\n\n"
        "crisprme.py extract-flanks\n"
        "\tWrites the genomic sequence around each off-target of a shortlist -- the "
        "REFERENCE flank and one flank per distinct observed haplotype (the "
        "--max-haplotypes most carried, 10 by default; --max-haplotypes 0 writes every "
        "one), with the samples carrying each and the protospacer marked -- so a site "
        "can be turned into a validation oligo order (FASTA + a TSV index, or the "
        "input table back out with the REF and ALT sequences as columns). The window is anchored on the "
        "target's two ends and parametric (3 nt beyond the protospacer and 6 beyond "
        "the PAM by default: a 32-mer for a 20-nt spacer), with named presets\n\n"
        "crisprme.py gnomAD-converter\n"
        "\tConverts gnomAD VCF files into CRISPRme compatible VCFs (supports "
        "gnomAD v3.1, v4.0, and v4.1 (incl. joint VCFs))\n\n"
        "crisprme.py generate-personal-card\n"
        "\tGenerates a personal card for specific samples by extracting all "
        "private targets\n\n"
        "crisprme.py generate-report\n"
        "\tBuilds a self-contained, shareable report (<jobid>_report.zip: "
        "offline report.html + integrated_results.tsv.gz) for a completed "
        "run\n\n"
        "crisprme.py cosmic-license {enable|disable|status}\n"
        "\tEnable/disable COSMIC (cancer) annotations, persistently. COSMIC is "
        "EXCLUDED by default; its commercial use requires a licence (Genome "
        "Research Ltd / Wellcome Sanger; https://www.cosmickb.org/terms/). `enable` "
        "asks for confirmation (or --accept for non-interactive use)\n\n"
        "crisprme.py scorer-env {create|check|update|list|doctor} [--gpu] [--force]\n"
        "\tManage the dedicated conda env(s) for ML off-target scorers "
        "(CRISPR-Bulge). `create` builds the env, `check`/`doctor` diagnose it, "
        "`update` repairs it, `list` shows status. Runs on CPU by default; --gpu "
        "builds the CUDA variant\n\n"
        "crisprme.py setup\n"
        "\tInitializes the legacy database by downloading all reference "
        "genomes, variant datasets, PAM definition files, and associated "
        "resources\n\n"
        "crisprme.py web-interface\n"
        "\tActivates CRISPRme's web interface for local browser use\n\n"
        "crisprme.py --version\n"
        "\tPrints CRISPRme version to stdout and exit\n\n"
        "For additional information on each CRISPRme functionality type <function> "
        "--help (e.g. 'crisprme.py complete-search --help')\n"
    )
    sys.exit(1)  # stop execution


def targets_scoring_cmd():
    """``crisprme.py targets-scoring --targets <file> --output <file>
    (--casoffinder | --columns guide=..,dna=..,chrom=..,pos=..,strand=..,mm=..)
    [--index-path <dir>] [--xlsx] [--device cpu|gpu|auto|cuda|metal] [--pam-length 3]
    [--position-base 0|1]``

    Score a user-supplied LIST of candidate off-target sites with the same CFD +
    CRISPR-Bulge calculations a normal CRISPRme+ report uses -- no genome search.
    Input is Cas-OFFinder output (``--casoffinder``, schema auto-detected) or a
    generic TSV with an explicit column mapping (``--columns``). With
    ``--index-path`` it also adds a per-site variant carrier overlay (the variants
    overlapping each site's window + their allele frequency / carrier count, read
    from the index's Dictionaries/registry_<vcf> tier).
    """
    if "--help" in input_args:
        print(targets_scoring_cmd.__doc__)
        print(
            "\n\t--targets        input site list (Cas-OFFinder output or a TSV)"
            "\n\t--output         output path (.tsv, or .xlsx with --xlsx)"
            "\n\t--casoffinder    parse the input as Cas-OFFinder output"
            "\n\t--columns        generic-TSV column map, e.g. "
            "guide=crRNA,dna=DNA,chrom=Chr,pos=Pos,strand=Strand,mm=Mismatches"
            "\n\t--index-path     installed variant index -> add the carrier overlay"
            "\n\t--device         CRISPR-Bulge scorer compute device: "
            "cpu | gpu | auto | cuda | metal (default cpu)"
            "\n\t--xlsx           write .xlsx instead of TSV"
            "\n\t--pam-length     PAM length in bp (default 3)"
            "\n\t--position-base  0- or 1-based input positions "
            "(default 0 for Cas-OFFinder, 1 for TSV)\n"
        )
        exit(0)

    def _val(flag, required=False):
        if flag not in input_args:
            if required:
                error(f"{flag} must be provided (see 'targets-scoring --help')")
            return None
        try:
            return input_args[input_args.index(flag) + 1]
        except IndexError:
            error(f"please provide a value for {flag}")

    targets = os.path.abspath(_val("--targets", required=True))
    if not os.path.isfile(targets):
        error(f"the file specified for --targets does not exist: {targets}")
    output = os.path.abspath(_val("--output", required=True))

    casoffinder = "--casoffinder" in input_args
    index_path = _val("--index-path")
    if index_path is not None:
        index_path = os.path.abspath(index_path)
        if not os.path.isdir(index_path):
            error(f"the directory specified for --index-path does not exist: {index_path}")
    device = _val("--device")
    if device is not None and device.lower() not in ("cpu", "gpu", "auto", "cuda", "metal"):
        error("--device must be one of: cpu | gpu | auto | cuda | metal")
    xlsx = "--xlsx" in input_args
    if "--pam-length" in input_args:
        try:
            pam_len = int(_val("--pam-length"))
        except ValueError:
            error("--pam-length must be an integer")
    else:
        pam_len = 3
    if "--position-base" in input_args:
        try:
            position_base = int(_val("--position-base"))
        except ValueError:
            error("--position-base must be 0 or 1")
        if position_base not in (0, 1):
            error("--position-base must be 0 or 1")
    else:
        position_base = None

    columns = None
    if not casoffinder:
        colspec = _val("--columns")
        if not colspec:
            error("provide --casoffinder (Cas-OFFinder output) or --columns "
                  "guide=..,dna=.. for a generic TSV")
        columns = {}
        for kv in colspec.split(","):
            if "=" not in kv:
                error(f"bad --columns entry {kv!r}; use key=value pairs")
            k, v = kv.split("=", 1)
            columns[k.strip()] = v.strip()
        if not (columns.get("guide") and columns.get("dna")):
            error("--columns must map at least guide=<col> and dna=<col>")

    # import lazily (the scorer/registry deps are only needed for this command).
    # script_path already IS the PostProcess dir (set to corrected_origin_path) and
    # is on sys.path from module load (line ~78); re-assert it to be robust.
    sys.path.insert(0, script_path)
    import targets_scoring as _ts

    if index_path is not None:
        # the registry tier the carrier overlay reads: one missing, or one that
        # build-index-only has not finished writing, is said in one line, not a traceback
        try:
            _ts._find_registry_dir(index_path)
        except (FileNotFoundError, ValueError) as _reg_err:
            error(str(_reg_err))
    n = _ts.run(
        targets, output, casoffinder=casoffinder, index_path=index_path,
        device=device, xlsx=xlsx, pam_len=pam_len, position_base=position_base,
        columns=columns,
    )
    print(f"targets-scoring: wrote {n} scored sites to {output}")


def extract_flanks_cmd():
    """``crisprme.py extract-flanks --targets <table> | --results <folder> --out <prefix>
    [--upstream 3] [--downstream 6] [--window W] [--preset <name>]
    [--length-policy anchored|fixed-total] [--orientation guide|genome]
    [--annotate-table <file>] [--alt-list] [--filter <expr>] [--filter-drop]
    [--reference <genome dir or FASTA>] [--vcf <VCF>] [--vcf-dir <dir>]
    [--samples <samplesID>] [--pam-file <file>] [--pam-motif M] [--pam-side S]
    [--block highest_CFD] [--anonymise] [--include-filtered] [--max-rows N]
    [--max-haplotypes 10] [--reference-only] [--preset-file <file>]``

    Write the genomic sequence around each off-target site of a shortlist, so a site
    can be ordered as validation oligos. Per input row it writes the REFERENCE flank
    and one flank per DISTINCT observed haplotype -- deduplicated by sequence, each
    with the samples (and the haplotype side, where the VCF is phased) that carry it --
    with the protospacer+PAM's offset and length marked inside every flank, so an indel
    that shifts the site is visible rather than miscounted. ``--max-haplotypes`` caps
    how many of a row's haplotypes are WRITTEN, in the companion files as well as in
    the optional list column: default 10, the ones that hold the off-target first;
    ``--max-haplotypes 0`` writes every one, and ``n_haplotypes`` /
    ``flank_alt_count`` always gives the row's true total.

    The window is anchored on the target's two ends: ``--upstream`` beyond the
    protospacer, ``--downstream`` beyond the PAM, in the GUIDE's orientation (3 and 6
    by default -- a 32-mer for a 20-nt spacer with a 3-nt PAM); ``--window W`` is the
    symmetric form. Which genomic side each padding lands on follows from the row's
    strand and from the run's own PAM, read from its records rather than assumed.
    ``--annotate-table`` writes the input table back out with the reference and the
    primary ALT sequence as columns, and ``--filter`` is a row expression over the
    table's own columns (with the CRISPR-Bulge sensitive operating point available as
    ``CB_SENSITIVE``).

    A sample whose genotype is unphased, has a missing allele, or whose records overlap
    in the window is REPORTED, never guessed (a stricter rule than the search's own
    observed-haplotype enumerator, which keeps an unphased individual as one putative
    set: README 2.2.12). Input is the report's top-N download or an
    integrated_results.tsv; with ``--results`` the reference, the VCFs and the samples
    list are read from the run's own records. Index the VCFs (``tabix -p vcf``) first:
    without a .tbi each is read end to end once before the first flank is written.
    """
    if "--help" in input_args or len(input_args) < 3:
        sys.path.insert(0, script_path)
        import extract_flanks as _ef
        _show_help(lambda: sys.stderr.write(_ef.help_text()), "--help" in input_args)

    def _val(flag, required=False):
        if flag not in input_args:
            if required:
                error(f"{flag} must be provided (see 'extract-flanks --help')")
            return None
        try:
            value = input_args[input_args.index(flag) + 1]
        except IndexError:
            error(f"please provide a value for {flag}")
        if value.startswith("--"):
            error(f"please provide a value for {flag}")
        return value

    def _all(flag):
        out, i = [], 0
        while True:
            try:
                i = input_args.index(flag, i) + 1
            except ValueError:
                return out
            if i >= len(input_args) or input_args[i].startswith("--"):
                error(f"please provide a value for {flag}")
            out.append(os.path.abspath(input_args[i]))

    targets = _val("--targets")
    results = _val("--results")
    if not targets and not results:
        error("give --targets <results table> or --results <results folder> "
              "(see 'extract-flanks --help')")
    out = _val("--out", required=True)

    def _bases(flag):
        """A whole, non-negative number of bases, or None where the flag is absent:
        None has to reach extract_flanks, which is what lets a --preset supply the
        value and a flag given here still beat it."""
        text = _val(flag)
        if text is None:
            return None
        try:
            value = int(text)
        except ValueError:
            error(f"{flag} must be an integer number of bases")
        if value < 0:
            error(f"{flag} must be 0 or more")
        return value

    window = _bases("--window")
    upstream = _bases("--upstream")
    downstream = _bases("--downstream")
    max_rows = _val("--max-rows")
    if max_rows is not None:
        try:
            max_rows = int(max_rows)
        except ValueError:
            error("--max-rows must be an integer")
        if max_rows < 0:
            error("--max-rows must be 0 or more (0: every row)")
    max_haps = _val("--max-haplotypes")
    if max_haps is not None:
        try:
            max_haps = int(max_haps)
        except ValueError:
            error("--max-haplotypes must be an integer")
        if max_haps < 0:
            error("--max-haplotypes must be 0 or more (0: every haplotype)")
    block = _val("--block")
    reference = _val("--reference")
    preset = _val("--preset")
    length_policy = _val("--length-policy")
    orientation = _val("--orientation")
    annotate_table = _val("--annotate-table")
    row_filter = _val("--filter")
    pam_file = _val("--pam-file")
    pam_motif = _val("--pam-motif")
    pam_side = _val("--pam-side")

    sys.path.insert(0, script_path)
    import extract_flanks as _ef

    if block is not None and block not in _ef.BLOCKS:
        error("--block must be one of: " + ", ".join(_ef.BLOCKS))
    if length_policy is not None and length_policy not in _ef.LENGTH_POLICIES:
        error("--length-policy must be one of: " + ", ".join(_ef.LENGTH_POLICIES))
    if orientation is not None and orientation not in _ef.ORIENTATIONS:
        error("--orientation must be one of: " + ", ".join(_ef.ORIENTATIONS))
    if pam_side is not None and pam_side not in _ef.PAM_SIDES:
        error("--pam-side must be one of: " + ", ".join(_ef.PAM_SIDES))
    try:
        _ef.run(
            targets=os.path.abspath(targets) if targets else None,
            results=os.path.abspath(results) if results else None,
            reference=os.path.abspath(reference) if reference else None,
            vcfs=_all("--vcf"), vcf_dirs=_all("--vcf-dir"), samples=_all("--samples"),
            out=os.path.abspath(out),
            window=window, upstream=upstream, downstream=downstream,
            preset=preset, preset_files=_all("--preset-file"),
            length_policy=length_policy, orientation=orientation,
            annotate_table=os.path.abspath(annotate_table) if annotate_table else None,
            alt_list="--alt-list" in input_args,
            row_filter=row_filter, filter_drop="--filter-drop" in input_args,
            pam_file=os.path.abspath(pam_file) if pam_file else None,
            pam_motif=pam_motif, pam_side=pam_side,
            block=block or _ef.DEFAULT_BLOCK,
            anonymise=("--anonymise" in input_args or "--anonymize" in input_args),
            include_filtered="--include-filtered" in input_args,
            max_rows=max_rows or 0,
            max_haplotypes=max_haps,
            reference_only="--reference-only" in input_args,
            genotype_store=_val("--genotype-store"),
            log=lambda m: print(m),
        )
    except _ef.FlankError as flank_err:
        # one line, the whole reason, no traceback: the same error style the other
        # commands use for an input they cannot resolve
        error(str(flank_err))


if len(sys.argv) < 2:
    # no arg? print help, and make no data folder: it made the seven of a data folder
    # (Genomes/, Results/, ...) wherever one ran it to read the help (C14)
    crisprme_help()
elif sys.argv[1] == "complete-search":  # run complete search
    _run_and_remove_annotation_tmpdirs(complete_search)
elif sys.argv[1] == "complete-test":  # run complete test
    complete_test_crisprme()
elif sys.argv[1] == "assembly-search":  # run diploid assembly search
    _run_and_remove_annotation_tmpdirs(assembly_search)
elif sys.argv[1] == "build-index-only":  # pre-build reusable reference index
    build_index_only()
elif sys.argv[1] == "download":  # fast HuggingFace download of reference data
    download_data()
elif sys.argv[1] == "publish-index":  # upload a prebuilt index to HuggingFace
    publish_index_cmd()
elif sys.argv[1] == "validate-test":  # run validate complete-test
    validate_test()
elif sys.argv[1] == "targets-integration":  # run targets integration
    target_integration()
elif sys.argv[1] == "targets-scoring":  # score a supplied list of off-target sites
    targets_scoring_cmd()
elif sys.argv[1] == "extract-flanks":  # flanking sequences per observed haplotype
    extract_flanks_cmd()
elif sys.argv[1] == "gnomAD-converter":  # run gnomad converter
    gnomAD_converter()
elif sys.argv[1] == "generate-personal-card":  # run create personal card
    personal_card()
elif sys.argv[1] == "generate-report":  # build shareable self-contained report
    generate_report()
elif sys.argv[1] == "cosmic-license":  # enable/disable COSMIC (cancer) annotations
    cosmic_license_cmd()
elif sys.argv[1] == "scorer-env":  # manage ML scorer conda env(s) (CRISPR-Bulge)
    scorer_env_cmd()
elif sys.argv[1] == "setup":  # run legacy database setup
    setup_database()
elif sys.argv[1] == "web-interface":  # run web interface
    web_interface()
elif sys.argv[1] == "--version":  # print version
    crisprme_version()
elif sys.argv[1] in ("--help", "-h", "help"):  # explicit help request (no error)
    _show_help(crisprme_help, True)
else:
    sys.stderr.write(f"ERROR! {sys.argv[1]} is not an allowed command!\n\n")
    crisprme_help()  # print help if invalid command is given
