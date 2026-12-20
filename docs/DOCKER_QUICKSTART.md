# CRISPRme Docker Quickstart — run the web interface in a few commands

> ℹ️ **CRISPRme+ (v2.10.2)** is the current release of the next-generation line
> (Python 3.11 + Dash 2.x, variant-aware SNP+indel co-occurrence, context-aware analysis
> mode — per-sample by default on genotyped+phased indexes, population-level on sites-only,
> with opt-out `--population-level`). For a frozen
> production/clinical baseline you can instead use the stable line
> **[CRISPRme 2.1.14](https://github.com/pinellolab/CRISPRme/releases/tag/v2.1.14)**.

This is the fastest way to get CRISPRme running with its point-and-click **web
interface**, with **no conda and no compiling**. You also avoid the ~410 GB of raw
variant data a from-scratch build needs, because you download prebuilt indexes
instead — and the command line uses those same downloads (sections 3–4), so this is
not a choice between the browser and the CLI. You copy a few commands, open a browser,
fill in a short form, and read the results.

Everything runs inside Docker, so the only thing you install is Docker itself.

The commands are written for bash. In zsh, the default shell of macOS, run
`setopt interactive_comments` once in the terminal before you paste them: an interactive zsh
reads the `#` of a comment as a word and runs the comment's text.

---

## 1. Install Docker (one time)

- **Mac / Windows:** install **Docker Desktop** — https://docs.docker.com/get-started/
- **Linux:** install **Docker Engine** — https://docs.docker.com/engine/install/

Then, in Docker Desktop → **Settings → Resources**, give Docker enough memory: the default
genome-wide HGDP + 1000 Genomes (HGDP1kGP) variant search is memory-intensive — give it **64 GB**
(32 GB can run out of memory on a genome-wide variant search). Smaller searches need less: the
self-test below fits in **16 GB** (README [§3.2.1](../README.md#321-single-chromosome-test)), and
the README's [System Requirements](../README.md#0-system-requirements) give what other searches
took. This applies to Docker Desktop only: on Linux, Docker Engine sets no memory cap, so
containers use host memory directly and there is nothing to configure.

> **Windows (WSL 2 backend): there is no memory slider.** Docker Desktop instead reports
> that *"resource limits are managed by Windows"* — Windows caps the whole WSL 2 VM, and
> the default is roughly half your RAM, so a 64 GB machine gives Docker only ~32 GB.
> Create `C:\Users\<YourUsername>\.wslconfig` if it does not exist; **if it already
> exists, add the `memory` line to its existing `[wsl2]` section** rather than adding a
> second one:
>
> ```ini
> [wsl2]
> memory=56GB
> ```
>
> Then run `wsl --shutdown` in PowerShell and restart Docker Desktop. Keep the value a few
> GB below your total RAM so Windows keeps some. You cannot allocate more than the machine
> physically has — if total RAM is under 64 GB, run genome-wide variant-aware searches on a
> workstation or cluster instead.

Confirm how much memory Docker actually got before downloading anything:

```powershell
# Windows (PowerShell) -- prints GB
(docker info --format '{{.MemTotal}}') / 1073741824
```

```bash
# macOS / Linux
docker info --format '{{.MemTotal}}' | awk '{printf "%.1f GB\n", $1/1073741824}'
```

> **Disk:** the batteries-included (variant-aware) setup is a **~70 GB download → ~150 GB
> on disk** (measured: 150.0 GB, with 2.8.1's archive of the default index; with 2.10.0's,
> from the Hub on 2026-11-18: a 71.5 GB download, 153.4 GB installed), and it peaks around
> 160 GB while the archives unpack, so keep **≈ 200 GB free** on the disk that holds your
> data folder. CRISPRme+ ships a
> **dict-less** variant index (no per-sample dictionaries). Installed, the genome is ~3 GB,
> the reference + variant genome indexes (the indel index included) ~97 GB, the compact
> allele-frequency registry ~8.6 GB (shipped uncompressed for fast lookups), the genotype
> store (for per-sample carrier annotation; `--no-genotypes` skips it) ~30.5 GB, the indel
> genotype store ~7.7 GB and the indel logs ~6.5 GB. The
> genotyped **HGDP + 1000 Genomes** (HGDP1kGP) default index is a 50.1 GB download with its
> panel's Dictionaries bundle and genotype store (27.8 + 16.4 + 5.9 GB), which 2.10.0 publishes
> once, beside the panel's indexes; the sites-only **mega** (five-source) index 26.1 GB with its
> bundle ([`PRECOMPUTED_INDEXES.md`](PRECOMPUTED_INDEXES.md) lists every archive). A
> reference-only setup is far smaller: ~44 GB installed (measured from the Hub: a 21.3 GB
> download, 44.1 GB installed), with a peak of 64.3 GB while it unpacks, so keep ~65 GB free.

Check Docker works, then pull the CRISPRme+ image:

```bash
docker run --rm hello-world

# Pull the current CRISPRme+ release.
docker pull pinellolab/crisprme:latest
```

> **Reproducibility:** `:latest` auto-updates to the newest release (and is the
> GPU-capable default). To pin an exact version instead, use `pinellolab/crisprme:v2.10.2`
> everywhere below in place of `:latest`. An image carries the CRISPRitz search engine it was
> tested with, of its own major.minor from 2.10.0 (CRISPRme+ 2.10.z runs on CRISPRitz 2.10.z:
> the [version policy](RELEASING.md#version-policy)); `crisprme.py --version` and
> `crispritz.py version` print the two.

> **Already have an older image?** Docker does **not** re-download a tag you already
> have — run `docker pull pinellolab/crisprme:latest` again to update. Skipping this makes an
> old image error with `download is not an allowed command`.

**Optional: check the image.** The self-test that CI runs downloads chromosome 22 with its
1000 Genomes variants, builds small test indexes, searches them, and compares the off-targets
with a brute-force ground truth. It took about 25 minutes at 8 threads on an Apple Silicon Mac in
testing. Run it in an empty folder of its own, not the data folder of step 2:

```bash
mkdir -p ~/crisprme_test && cd ~/crisprme_test
docker run --rm -e CRISPRME_ALLOW_ONDEMAND_BUILD=1 \
  -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py complete-test --chrom chr22 --vcf_dataset 1000G --thread 8
# expect: 6 passed, 0 failed, 0 skipped
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py validate-test --chrom chr22
```

Pass the variable with `-e`, as above: written in front of `docker run` it is set on your
computer only, not in the container, so `complete-test` finds no prebuilt index and exits
with status 2, having tested nothing. `CRISPRME_ALLOW_ONDEMAND_BUILD=1` selects the benchmark
mode.

## 2. Make a folder to hold your data and results

Everything CRISPRme downloads and produces will live here (so it is kept between
runs). Pick any folder:

```bash
mkdir -p ~/crisprme && cd ~/crisprme
```

> In every command below, `-v "${PWD}:/DATA"` shares *this* folder with the
> container as `/DATA`. That is how your downloads and results are saved to your
> computer instead of disappearing when the container stops. Everything — the
> shared inputs (genomes, indexes, VCFs, annotations) **and** your per-search
> `Results/` — lives under this one folder; see [`DATA_LAYOUT.md`](DATA_LAYOUT.md)
> for exactly what goes where.

## 3. Download the reference data (one time, minutes — not hours)

This pulls the human genome, annotations, PAM files and sample lists from the
CRISPRme HuggingFace mirror (a fast CDN). It replaces the old multi-hour `setup`:

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py download --what all --path /DATA
```

## 4. Download a prebuilt index (one time, minutes — skips a long build)

Bulge-enabled searches need a genome **index**. Building it yourself takes a while (a search
builds a missing one; the published `20-NRR_3_hg38`, built for up to 2 + 2 bulges, took 47 min on
16 threads, with 29 GiB of memory, in the release's rebuild, and longer on fewer threads);
instead, download the ready-made SpCas9 NRR (NGG, NAG, NGA, NAA) index, the default PAM's since
2.10.0 (it was NRG = NGG + NAG).

> **On hg38 you already have this one** — `--what all` in step 3 downloads
> `20-NRR_3_hg38` for you. Change `--index-name` in the command below to add a
> *different* index: another PAM's reference index (`20-NGG_3_hg38`, `20-NRG_3_hg38`,
> SaCas9 `22-NNGRRN_3_hg38`, Cas12a `TTTN-20_3_hg38` / `TTTN-23_3_hg38`), or the PAM-less
> general one that serves any 3′ PAM of up to 8 nt (`20-NNNNNNNN_3_hg38`; 2.8.1's 3-nt
> `NNN_3_hg38` is not built again). The NRR index already serves an NGG, NAG, NRG or NGA search: a
> search prunes an index to its PAM by itself when no installed index serves it unpruned
> (one of that PAM, or a PAM-less one of its width), and says so (`--prune-pam`). For a PAM or a
> guide length no published index serves, or another reference genome, build the index yourself (see
> **"Installing more indexes"** at the bottom). Variant indexes are always a separate
> download (see below).

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py download --what index --index-name 20-NRR_3_hg38 --path /DATA
```

For a variant-aware search (what the default web search uses), download one of the
complementary production indexes — the recommended default is the fully phased
**HGDP + 1000 Genomes** panel:

```bash
# Recommended default — HGDP + 1000 Genomes (4,091 samples = 925 HGDP + 3,166 1000 Genomes),
# jointly SHAPEIT5-re-phased. CONFIRMED cis haplotypes with named per-sample carriers + exact
# joint AF throughout, including the seven genetic regions of HGDP (per-sample analysis is the
# default of this phased index).
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP --path /DATA

# Sites-only "mega" panel — five sources (1000G-2021 + HGDP + gnomAD v4.1 + TOPMed + AoU),
# per-dataset AF + cross-source AF_max. PUTATIVE haplotypes with a conservative min-AF bound.
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_mega --path /DATA
```

The web interface picks these up automatically — a search that uses the default NRR PAM
(SpCas9: NGG, NAG, NGA and NAA) with up to 2 bulges will reuse them instead of rebuilding,
and so does a search of NGG, NAG, NRG or NGA, pruned to that PAM.
(Need a different nuclease? See **"Installing more indexes"** at the bottom.)

> **Analysis mode (context-aware default) — per-sample vs population-level.** The axis is
> genotype resolution, not speed. By default `complete-search` auto-selects the mode from the
> index: on a **genotyped+phased** panel (HGDP + 1000 Genomes [the default], HPRC)
> it runs **per-sample** — resolving per-sample genotypes into observed haplotypes with named
> carriers + CONFIRMED cis phasing + exact joint AF; on a **sites-only / unphased** panel (e.g.
> the mega panel) it runs **population-level** — a small set of worst-possible representatives
> per variant window (reference + minimum-edit + maximum-CFD), which removes the per-haplotype
> enumeration wall and is lossless for detection. Add **`--per-sample`** (CLI) or pick
> **Per-sample** in the web form to force resolution — it's a no-op on the sites-only mega panel
> (no genotypes to resolve), and the web form disables it there. Add **`--population-level`**
> (CLI) or pick **Population-level** in the web form to force the worst-case screen even on
> a genotyped+phased panel (a resolution choice, whose speed depends on the panel: on the
> indexes CRISPRitz 2.10.0 builds per-sample is the faster on a dense panel of many samples
> such as HGDP + 1000 Genomes, and population-level can be on a small panel such as HPRC). The
> shareable report states which mode ran.

## 5. (Optional, advanced) Add the raw source VCFs

CRISPRme's superpower is finding off-targets created by genetic variants — and the
`20-NRR_3_hg38+hg38_HGDP1kGP` index you downloaded in step 4 **already** makes the
default web search variant-aware. You do **not** need the raw VCFs for that.

Sample-level analyses — named carriers, per-sample output, personal risk cards —
come from the **genotype store that ships with the variant index** (`download --what
index` fetches it alongside the index unless you pass `--no-genotypes`), not from raw
VCFs. You need the VCFs only to build an index yourself, for example for another PAM.
The default repo (`lucapinello/crisprme-data`) hosts the source VCFs of the three panels,
`hg38_HGDP1kGP` (29 GB), `hg38_HPRC` and `hg38_mega` (about 2 GB each). Its `hg38_HPRC` is HPRC
graph v2.0, the input of 2.8.1's archives: 2.10.0's HPRC index reads v2.1's normalised VCFs, in
`lucapinello/crisprme_plus_indices` (`hf download lucapinello/crisprme_plus_indices --include
"build-inputs/hg38_HPRC/*" --repo-type dataset --local-dir .`; to build from them, put the VCFs
and their `.tbi` under `VCFs/hg38_HPRC/`), or use its kit (`download --what build-inputs
--dataset hg38_HPRC`). HGDP + 1000 Genomes' VCFs, for one:

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py download --what vcf --dataset hg38_HGDP1kGP --path /DATA
```

They land in `VCFs/hg38_HGDP1kGP/`; build from them with `build-index-only` (see
[`PRECOMPUTED_INDEXES.md`](PRECOMPUTED_INDEXES.md)). For a new PAM on HGDP + 1000
Genomes, HPRC or mega, the pre-enriched kit of 2.10.0 (`download --what build-inputs --dataset
hg38_HGDP1kGP`, from `lucapinello/crisprme_plus_indices`) is the faster route.

## 6. Start the web interface

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA -p 8080:8080 -it \
  pinellolab/crisprme:latest crisprme.py web-interface
```

`-p 8080:8080` connects the app inside the container to your browser. Leave this
running, and open:

**http://127.0.0.1:8080**

(If you started it on a remote server, use that server's address instead of
`127.0.0.1`.)

## 7. Run a search in the browser

1. Enter a **guide/spacer** sequence (e.g. `CTAACAGTTGCTTTTATCAC`).
2. Choose the **PAM** — the default **`20bp-NRR-SpCas9`** (NGG, NAG, NGA, NAA) matches the
   shipped index and the **Load Example** button — and the **genome** (`hg38`).
3. Leave the default **Maximum edits** slider (6) for a quick search — it caps the
   total mismatches + DNA/RNA bulges (the default resolves to 4 mismatches + 1 DNA +
   1 RNA bulge) — or open **Advanced options** to set
   mismatches / DNA bulges / RNA bulges individually (e.g. 4 / 1 / 1). The recommended
   default variant index (**HGDP + 1000 Genomes**, `20-NRR_3_hg38+hg38_HGDP1kGP` — the one you
   downloaded in step 4) is pre-selected, so the search is variant-aware out of the box.
4. Give the job a name and click **Submit**. (Optionally tick **Notify me by
   email** to be sent a results link when the job finishes — set your SMTP details
   once under **Settings → Email notifications**.)
5. Watch the live status page; when it finishes, open the **Results** to explore
   the off-targets, scores and plots. Each off-target carries a **CFD** score plus a
   **CRISPR-Bulge** machine-learning score (Yaish & Orenstein, NAR 2024) reported
   alongside it. Per-sample tabs (Summary by Sample and
   **Personal Risk Cards**) appear only when the search is variant-aware.

Functional annotations (ENCODE cCREs / SCREEN + DHS + GENCODE) are applied
automatically — the built-in bundle is enabled by default, so there is nothing to
pick on the search form. To add your own annotation BEDs or turn tracks on/off, use
**Settings → Data Manager → Manage annotations** (local mode only).

`Gene_region` — where the off-target sits relative to the nearest protein-coding
gene: `CDS`, `5'UTR`, `3'UTR`, `exon`, `intron`, or `intergenic`, coherent with
`Gene_distance_kb` (`intergenic` iff distance > 0). Present in the curated report
table, all download TSVs, and the raw `integrated_results.tsv`.

> **Cancer-gene annotations: IntOGen on by default, COSMIC by licence.** Off-targets are
> flagged as cancer-driver genes by default using **IntOGen** (an `Annotation_INTOGEN`
> column) — its data is **CC0** (public domain), so it is free for academic and commercial
> use, no attestation needed. **COSMIC** (the curated Cancer Gene Census) is a separate,
> richer catalogue whose **commercial use requires a licence**
> ([terms](https://www.cosmickb.org/terms/)), so it is **OFF by default** and excluded from
> results unless you attest a licence — the **Settings → "COSMIC cancer annotations
> (licence)"** checkbox, or on the CLI `crisprme.py cosmic-license enable` (add `--accept`
> for a non-interactive/Docker run). The choice persists, so you only set it once.

Your results are saved on your computer under `~/crisprme/Results/<job name>/`.

To stop the web server, press **Ctrl+C** in the terminal.

---

## 8. Run a search from the command line (no browser)

The same batteries install runs a search directly from the command line — handy
for scripting or a headless server, with results identical to the web interface.
Put your 20 nt spacer(s) in a file, one per line, **with the PAM positions written as `N`**
(a 20 nt spacer for a 3 nt PAM gets `NNN` appended), then run `complete-search`. The
`download --what index` step already wrote the `list_vcf.txt` / `list_samplesID.txt` the
search reads, so from your working folder:

```bash
# 20-nt spacer + NNN for the 3 PAM positions
printf '%s\n' CTAACAGTTGCTTTTATCACNNN > my_guide.txt

docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py complete-search \
    --genome Genomes/hg38 --pam PAMs/20bp-NRR-SpCas9.txt \
    --guide my_guide.txt \
    --vcf list_vcf.txt --samplesID list_samplesID.txt \
    --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
    --gene_annotation Annotations/gencode.protein_coding.bed.gz \
    --mm 4 --bDNA 1 --bRNA 1 --per-sample --output my_search --thread 4
```

> **Making this run on any machine.** `--thread 4` is deliberately modest — raise it to
> match your cores (16–32 is a good max on a big node; higher rarely helps). A
> genome-wide run needs tens of GB of scratch: if your host's `/tmp` is small (common
> on HPC / in containers) add `-e CRISPRME_TMPDIR=/DATA/crisprme_tmp` to the
> `docker run` so temp lands on your mounted data disk instead. `--per-sample` adds the
> genotype resolution (named carriers) and reads the genotype store, which needs more RAM;
> on the indexes CRISPRitz 2.10.0 builds it is faster than `--population-level` on a dense
> panel of many samples such as the default HGDP + 1000 Genomes one (the population-level
> analysis reads no haplotype and so skips none of the dense windows' raw targets), and can
> be slower on a small panel such as HPRC. No GPU is required (CPU is the default and always
> works). If anything fails, see [Troubleshooting](TROUBLESHOOTING.md).

- `--mm` is mismatches; `--bDNA` / `--bRNA` are DNA / RNA bulges. For a wider
  search raise `--mm` first, e.g. `--mm 6 --bDNA 1 --bRNA 1 --max-total-edits 8`: on the
  indexes CRISPRitz 2.10.0 builds, which code every allele, more than 1 DNA + 1 RNA bulge makes
  the variant search of the dense loci (the immunoglobulin loci) explode, to many hours or out
  of memory, unless `--max-total-edits` is 3 or less, and `complete-search` warns (see the
  README's "What the default search costs"). On the IGL locus alone the variant search wrote
  0.76 million SNP and 4.5 million indel raw targets at 4 + 1 + 1, 1.6 and 8.5 million at
  6 + 1 + 1 with a cap of 8, and 33.7 and 204 million at 4 + 2 + 2 with the default cap of 6
  (93.8 million SNP raw targets with a cap of 8), the indel counts on the fake-indel windows of
  25/27 of 2.10.0's development (at 4 + 1 + 1 its windows of 30/30 write about 30% more).
  A later release of CRISPRme+ is planned to search those loci's haplotypes themselves (README,
  the same section). In the web form the per-type values live under **Advanced options**, while
  the **Maximum edits** slider is the total budget — the equivalent of `--max-total-edits`.
- `--max-total-edits` caps the **total** edits (mismatches + bulges) in one alignment,
  and defaults to 6. Setting it *below* `--mm + --bDNA + --bRNA` is the point of the
  flag: `--mm 4 --bDNA 1 --bRNA 1 --max-total-edits 4` allows 4 mismatches, or
  3 mismatches + 1 bulge, but not 4 mismatches + 1 bulge. Setting it at or above the
  sum disables the cap. (The cap applies to the alignment the search performs, so the
  REF-based mismatches + bulges reported for a variant site can exceed it; pure
  reference off-targets never do.)
- `--per-sample` resolves per-individual genotypes: it names the **carrier samples**
  and marks co-occurring variants **CONFIRMED cis** (phased) / **PUTATIVE co-carrier**
  (unphased) with the exact joint allele frequency. It needs a genotyped index
  (HGDP + 1000 Genomes [the default], or HPRC); on these phased panels per-sample
  is already the context-aware default, so use `--population-level` to force the
  worst-case screen (a resolution choice: on the indexes CRISPRitz 2.10.0 builds it is the
  slower on HGDP + 1000 Genomes, and can be the faster on HPRC), and note per-sample is inert
  on the sites-only *mega* index. Either way
  the search is variant-aware with allele frequencies and rsIDs.
- COSMIC cancer rows ship in the annotation bundle but are **off by default**
  (licence-gated) — enable with `crisprme.py cosmic-license enable`; IntOGen
  cancer-driver flags are on by default.
- Results land in `Results/my_search/` inside your working folder.

Build the same shareable one-file report the web **Download report** button
produces (a self-contained `report.html` inside a ZIP):

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py generate-report --result-dir Results/my_search
# -> Results/my_search/<jobid>_report.zip
```

On Singularity/Apptainer the commands are identical, wrapped as
`apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif crisprme.py ...`
(use `apptainer run`, not `apptainer exec` — `exec` bypasses the image entrypoint,
so `crisprme.py` is not found on `PATH`). Run it from your working folder: both
`crisprme.sif` and `${PWD}` are resolved relative to where you are. The same
complete-search, end to end:

```bash
apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py complete-search \
    --genome Genomes/hg38 --pam PAMs/20bp-NRR-SpCas9.txt \
    --guide my_guide.txt \
    --vcf list_vcf.txt --samplesID list_samplesID.txt \
    --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
    --gene_annotation Annotations/gencode.protein_coding.bed.gz \
    --mm 4 --bDNA 1 --bRNA 1 --output my_search --thread 4
# then build the shareable one-file report:
apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py generate-report --result-dir Results/my_search
```

### Run on a GPU (optional)

The default image `pinellolab/crisprme:latest` is **GPU-capable**. On an NVIDIA host,
add `--gpus all` to `docker run` and pass `--compute-backend cuda` to run the
**CRISPR-Bulge** machine-learning scorer on the GPU; it **falls back to CPU
automatically** when no GPU is present, so the same command is safe everywhere. The
amd64 image bundles CUDA; arm64 (Apple Silicon) and Docker-on-Mac are always CPU.
The Windows installer auto-adds `--gpus all -e CRISPRME_COMPUTE_BACKEND=cuda` when Docker exposes a GPU; the macOS/Linux script does not.

GPU pays off on **large / dense searches**; a tiny single-guide run is often faster
on CPU because of GPU initialization overhead.

```bash
docker run --gpus all --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest \
  crisprme.py complete-search \
    --genome Genomes/hg38 --pam PAMs/20bp-NRR-SpCas9.txt \
    --guide my_guide.txt \
    --vcf list_vcf.txt --samplesID list_samplesID.txt \
    --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
    --gene_annotation Annotations/gencode.protein_coding.bed.gz \
    --mm 4 --bDNA 1 --bRNA 1 --output my_search --thread 4 \
    --compute-backend cuda
```

---

## Running on HPC with Singularity / Apptainer

On a cluster you usually cannot run Docker, but Singularity/Apptainer runs the
same image without admin rights or a background service. Most clusters already have it
(the command is `apptainer`, or `singularity` on older systems — they are
interchangeable).

```bash
# 1. pick a working folder, then build the image into it
#    Needs room for the ~150 GB of data, the ~3.7 GB .sif and your results -- so ~200 GB
#    free. Any location works as long as it has that much space; check
#    before you start, since home directories are often quota-limited. (On filesystems
#    that bill allocated blocks rather than file sizes, expect the reported usage to be
#    noticeably higher than the file sizes suggest.)
#    Pull from inside this folder: `crisprme.sif` below is a relative path, so every
#    later command must run from the same place.
mkdir -p /path/to/crisprme && cd /path/to/crisprme
# a ~3.7 GB .sif file (amd64; ~1.7 GB on Apple Silicon); no admin rights needed
apptainer pull crisprme.sif docker://pinellolab/crisprme:latest

# 2. download data + a prebuilt index (still in that same folder)
apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py download --what all --path /DATA

# Recommended default — HGDP + 1000 Genomes (4,091 samples = 925 HGDP + 3,166 1000
# Genomes), jointly SHAPEIT5-re-phased: CONFIRMED cis haplotypes with named per-sample
# carriers + exact joint AF (per-sample analysis is the default of this phased index).
apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP --path /DATA
# (The index above bundles its genotype store, so sample-level analyses / named
#  carriers work too — no raw VCFs needed. The source VCFs are hosted too, for
#  building an index yourself: --what vcf --dataset hg38_HGDP1kGP.)

# 3. launch the web interface
apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py web-interface
# then open http://127.0.0.1:8080 on that machine, or tunnel to it (below)
```

**Opening the interface from your own computer (SSH tunnel).** The server listens on
port 8080 on whatever machine runs it (where another program holds 8080, as on a shared
node, add `--port 8090`, or any free port, to `crisprme.py web-interface`, and use that
port below), so from your laptop:

```bash
# CRISPRme running on the login node you SSH into:
ssh -N -L 8080:127.0.0.1:8080 user@cluster-login
# CRISPRme running in a job on a compute node:
ssh -N -L 8080:<compute-node>:8080 user@cluster-login
```

Then open <http://localhost:8080>, and leave that `ssh` command running while you use
the interface. A VPN does not change these commands; it only affects whether you can
reach the cluster at all. If it will not connect, see
[Troubleshooting](#troubleshooting).

Three Singularity-specific notes:
- **On a GPU node, pass `--nv`.** Apptainer does **not** expose the host's GPUs by
  default, so without it the scorer runs on the CPU and says nothing. The amd64 image
  bundles CUDA TensorFlow, so `--nv` plus the `cuda` backend is all it needs:

  ```bash
  apptainer run --nv --env CRISPRME_COMPUTE_BACKEND=cuda \
    --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
    crisprme.py complete-search ... --compute-backend cuda
  ```

  Verify with `apptainer run --nv ... crisprme.py scorer-env check`, which runs a real
  compute self-test. (Measured on two A100s: without `--nv` TensorFlow sees 0 GPUs,
  with it, 2.)
- **Use `apptainer run`, not `apptainer exec`.** `run` executes the image's
  entrypoint, which activates the conda environment so `crisprme.py` is on the
  PATH; `exec` skips it and you get `crisprme.py: not found`.
- **Networking is the host's.** Apptainer shares the host network, so there is no
  `-p` port mapping — the app is reachable directly at port **8080**, which must be
  free on that node. On a shared login node, run on a compute node / interactive
  session instead.

Everything else (the web form, results, downloading more indexes) is identical to
the Docker instructions above.

### Submitting to a scheduler (SLURM)

A genome-wide variant-aware search is a batch job, not a login-node job. Map the
CRISPRme flags onto your `#SBATCH` directives:

- `--thread N` → `#SBATCH --cpus-per-task N` (match the two; e.g. `--thread 8`
  with `#SBATCH --cpus-per-task 8`).
- Memory → `#SBATCH --mem`. On the indexes of 2.10.0, the README guide's genome-wide
  variant-aware search took **38 GB** in all on 8 threads and 63 GB on 16, and on 32 the gates'
  searches of HGDP + 1000 Genomes whose summed memory was measured, the README guide with NRG,
  TRAC and the ACTGA guide, took 109–119 GB, and other searches may need more (the release's
  gates; the README's [System Requirements](../README.md#0-system-requirements)), so request
  e.g. `#SBATCH --mem=80G` for `--thread 8`, and more for more threads.

```bash
#!/bin/bash
#SBATCH --job-name=crisprme
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=24:00:00

apptainer run --bind "${PWD}:/DATA" --pwd /DATA crisprme.sif \
  crisprme.py complete-search \
    --genome Genomes/hg38 --pam PAMs/20bp-NRR-SpCas9.txt \
    --guide my_guide.txt \
    --vcf list_vcf.txt --samplesID list_samplesID.txt \
    --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
    --gene_annotation Annotations/gencode.protein_coding.bed.gz \
    --mm 4 --bDNA 1 --bRNA 1 --output my_search --thread 8
```

> **Do NOT run a genome-wide variant search on a login node** (on the indexes of 2.10.0 it took
> 38 GB on 8 threads, 63 GB on 16 and over 100 GB on 32). It will
> exhaust shared login-node memory and be killed (and disrupts other users).
> Submit it with `sbatch`, or use an interactive compute-node session.

---

## Installing more indexes (as you need them)

An index is built for a **PAM + bulge count + genome** (it also serves a PAM its own PAM holds,
pruned, and fewer bulges: an NRR index serves NGG, NAG, NGA and NRG). Download whichever you
need by its **exact published name** — for example the five-source sites-only
**mega** index (a useful complement to the default genotyped HGDP + 1000 Genomes index):

```bash
docker run --rm -v "${PWD}:/DATA" -w /DATA pinellolab/crisprme:latest crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_mega --path /DATA
```

To see which indexes are published, browse the dataset repository
(`lucapinello/crisprme_plus_indices`, folder `indexes/`, for the indexes of 2.10.0; 2.8.1's
are in `lucapinello/crisprme-data` and, PAM-less with an 8-nt flank,
`lucapinello/crisprme-data-general-index`) — the names there are exactly what you pass to
`--index-name`, and `download` picks the repo for you.

If an index you need is **not** published, build it once: every later search reuses it.
A web search builds a missing **reference** index itself, from the installed genome, before it
searches (for hg38 with NRR, the default PAM, 47 min on 16 threads in the release's rebuild, and
longer on the 4 threads a web search uses; NGG 11 and NRG 22 min on 16). A **variant** index it
does not build for bulges: the search form offers a variant panel only the bulges its installed
index supports (0 when it has none yet, and that first 0-bulge search prepares the
variant genome and the index of its indels from the panel's VCF files, one per chromosome,
which can take hours on a full genome; a panel added as a single multi-chromosome VCF file
is split only when its index is built, so the form has you build that one first; without
the panel's VCF files or its enriched genome it stops and says what to do). Build
it ahead of time in **Settings**, under "Build an index locally", or from the command
line with `crisprme.py build-index-only` (the same `--genome`/`--pam`/`--bDNA`/`--bRNA`,
and `--vcf`, you plan to search with); see
[`PRECOMPUTED_INDEXES.md`](PRECOMPUTED_INDEXES.md).

Or do all of this **from the browser**: the web interface has a **Settings /
Data Manager** page (the button on the home page, or `/settings`) where you can
add genomes, indexes, VCF datasets, annotations and PAMs — including downloading
a UCSC assembly by name, pre-building a variant-aware index, checking disk usage,
and deleting data you no longer need. See
[`SETTINGS_DATA_MANAGER.md`](SETTINGS_DATA_MANAGER.md).

## Troubleshooting

- **The genome/PAM dropdowns are empty** → you skipped step 3. Run
  `crisprme.py download --what all --path /DATA` (inside Docker, as above).
- **Browser can't connect to `127.0.0.1:8080`** → with Docker, make sure the
  `docker run` in step 6 includes `-p 8080:8080` and is still running. If CRISPRme is
  running on a remote machine or a cluster, `127.0.0.1` is *your own* computer, not
  that machine: you need the SSH tunnel from the
  [HPC section](#running-on-hpc-with-singularity--apptainer), and it has to stay
  running the whole time. If the page spins forever instead of failing outright, a
  stale tunnel from a dropped connection (VPN, sleep) may still be holding the local
  port — stop it, re-open the tunnel, then use a new browser tab.
- **`Cannot connect to the Docker daemon`** → Docker Desktop is not running (Mac /
  Windows): start it, wait for it to finish starting, then re-run. On Linux, start the
  service (`sudo systemctl start docker`).
- **The SSH tunnel itself will not connect** → some clusters disable port forwarding
  (`AllowTcpForwarding no`); ask your administrators. On Windows, local port 8080 can
  collide with a reserved port, so use a high local port instead
  (`ssh -N -L 45092:127.0.0.1:8080 ...`) and open <http://localhost:45092>.
- **Who can reach the interface while it runs** → it binds all interfaces and has no
  authentication, so anyone who can reach that machine on port 8080 can use it. Most
  clusters firewall compute nodes, but do not run it on a public-facing host.
- **Results disappeared after closing the container** → make sure every command
  includes `-v "${PWD}:/DATA"` so files are written to your folder, not the
  throwaway container.
- **A search ran out of memory** → raise Docker's memory limit (step 1), or
  start with a smaller search (fewer mismatches/bulges, or one chromosome).
- **(CLI) `guide '...' is 20 nt but the PAM expects a padded length of 23 nt`** →
  on the command line each guide in the guide file must be padded to the PAM length
  with `N`s for the PAM positions. For a 20 bp SpCas9 spacer with a 3 nt PAM, append
  `NNN` (e.g. `ACTGAAATCTGTAAGCAGGCNNN`). The pre-flight validator catches this before
  the search starts. (The **web interface** pads automatically — you only type the
  spacer there.)
- **(CLI) `Output folder /DATA/Results/<name> not empty!`** → `--output <name>` must
  name a folder that does not already exist. If a previous run **aborted at the
  validation step** (e.g. the guide-padding error above), it can leave behind a small
  setup folder that blocks a re-run with the same name. Delete it
  (`rm -rf Results/<name>`) or pick a new `--output` name, then re-run.
- **`download` fails with `Not enough free disk space` (or a small/HPC home
  directory)** → the download first caches files under `~/.cache/huggingface`.
  On systems with a small home (many HPC clusters), point that cache at a roomy
  disk by adding `--env HF_HOME=/DATA/hf_cache` to your `docker`/`apptainer`
  command (or `export HF_HOME=/big/disk/hf_cache` for a source install). `/DATA`
  is already bind-mounted, so the cache lands next to your data.
- **`Bind for 0.0.0.0:8080 failed: port is already allocated`** → another
  container is already using port 8080. Stop it (`docker ps`, then
  `docker stop <id>`), or map a different host port with `-p 8081:8080` and open
  http://127.0.0.1:8081.
- **Hidden `.build-index-only-*` folders take disk space after a container stop** →
  a `docker stop` (or quitting Docker Desktop) while a Settings build runs kills the
  build before it can clean up, and a build in a new container cannot tell whether
  that one still runs elsewhere, so it leaves its folder, which can be as large as
  the finished index (the Settings page names such folders when a build ends). Once
  no CRISPRme container is building, remove them from your data folder (a `find` of each
  name pattern, which does the same pasted into bash or into zsh, the default shell of macOS;
  an `rm -rf` of the three patterns removed none of them in zsh where one matched nothing):

  ```bash
  find genome_library -mindepth 1 -maxdepth 1 -name '.build-index-only-*' -exec rm -rf -- {} +
  find Genomes -mindepth 1 -maxdepth 1 -name '.build-index-only-enrich-*' -exec rm -rf -- {} +
  find Dictionaries -mindepth 1 -maxdepth 1 -name '.build-index-only-dicts-*' -exec rm -rf -- {} +
  ```

- **Search finished but the results table is empty (or shows no variant
  off-targets)** →
  1. Thresholds too strict — raise **Maximum edits**, and if you opened Advanced
     options check the DNA and RNA bulges are not both `0`.
  2. Reference-only selected — keep the pre-selected **variant** index (not **Reference
     only**) to get variant off-targets.
  3. Variant index not installed — re-run
     `crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP --path /DATA`
     (the recommended default panel).
  4. Confirm success: `Results/<name>/log_error_no_check.txt` is empty and
     `*.integrated_results.tsv` is non-empty. (A job that runs to the end renames its
     `log_error.txt` to `log_error_no_check.txt`. A job that is still running, failed, or
     found no off-targets keeps `log_error.txt`, so check whichever of the two exists. A job
     that found no off-targets says `No off-targets found` in its `log.txt` and writes no
     `*.integrated_results.tsv`.)

For the full web-interface reference (every form field, all the result tabs),
see [`crisprme_web_interface_user_guide.md`](crisprme_web_interface_user_guide.md).
