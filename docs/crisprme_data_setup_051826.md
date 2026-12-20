# CRISPRme: Setup and Usage Guide

> **Prefer the modern download flow for first-time setup.** For a fresh install, the fastest path
> is the Docker quickstart + `crisprme.py download` (fetches the reference data and a prebuilt
> index on demand) — see [`DOCKER_QUICKSTART.md`](DOCKER_QUICKSTART.md) and
> [`PRECOMPUTED_INDEXES.md`](PRECOMPUTED_INDEXES.md). This guide's full from-scratch data setup
> (Section 2) is kept for reference and advanced/offline builds; Sections 4 (new VCF) and 5 (new
> PAM / nuclease) remain the canonical how-tos for those tasks.

Installation (Section 1) and setup of the default data (Section 2) need to be completed only
once. After that, running a new search on this data simply involves editing a single guide file
and re-running one search command (Section 3). Information on how to include a new VCF dataset (Section 4) and a new PAM (Section 5) are also detailed.

---

## Section 1. Install CRISPRme

*Estimated time: ~5 minutes on a standard internet connection.*

The commands of this guide are written for bash. In zsh, the default shell of macOS, run
`setopt interactive_comments` once in the terminal before you paste them: an interactive zsh
reads the `#` of a comment as a word and runs the comment's text.

### Configure Bioconda channels (one-time)

```bash
# conda config even with Mamba: Mamba 2 (current Miniforge) has no `config --add`
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

### Create and activate the environment

```bash
# CRISPRme+ (2.10.2) from source, Python 3.11 (or from Bioconda instead: README §1.1):
git clone https://github.com/pinellolab/crisprme-plus.git && cd crisprme-plus
# env 'crisprme' (Python 3.11)
mamba env create -f environment.yml
mamba activate crisprme
bash install_from_source.sh
```

### Verify the installation

```bash
crisprme.py --version
```

---

## Section 2. Set up the default reference data (one-time)

*Estimated disk usage: ~410 GB total (~16 GB 1000G + ~390 GB HGDP + ~4 GB genome). Download time depends heavily on FTP server speed and your network; expect several hours.*

Note that this from-scratch `crisprme.py setup` path builds the **legacy** 1000 Genomes Phase 3 (2,548) + HGDP (929) panel (~410 GB), which **differs** from the shipped re-phased HGDP1kGP (4,091-sample) default; for the default, use `crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP` instead.

This section downloads the standard legacy bundle — hg38 genome, 1000 Genomes Phase 3 (~16 GB), and HGDP (~390 GB) — and builds all config and PAM files automatically via the built-in `setup` command. You run this once per machine, then skip straight to Section 3 for every search.

### 2a. Choose your working directory

```bash
# EDIT THIS: set the path where CRISPRme will store all data and results
CRISPRME_DIR="$HOME/my_crisprme_run"
```

### 2b. Run crisprme.py setup

With your `crisprme` environment active, run the setup command, passing your chosen directory with `--path`:

```bash
crisprme.py setup --path "$CRISPRME_DIR"
```

The command creates the directory structure if it does not exist and runs all data download and configuration steps automatically. It is resumable: if a connection drops, re-running the same command skips any files that already pass an MD5 integrity check. See Appendix A2 for step-by-step details on exactly what the setup command does.

**Testing setup with a single chromosome first (optional)**

To verify the full pipeline on a small download before committing to the full ~410 GB, pass `--chrom` with any canonical chromosome label (chr1–chr22 or chrX):

```bash
crisprme.py setup --chrom chr22 --path "$CRISPRME_DIR"
```

This downloads only the chr22 genome FASTA and VCF files for both 1000G and HGDP. Once you have confirmed the setup, re-run with `--chrom all` to fetch the full genome.

### If setup fails partway through

By default, each asset is checked with an MD5 digest before downloading. Simply re-running the same command will resume from where it left off, skipping anything that is already valid. To force a full re-download regardless of what is already present, add `--force`. 

### Common issues

- **FTP timeout**: re-run the setup command; incomplete files will be retried automatically.
- **`bgzip` not found**: ensure the `crisprme` environment is active (`mamba activate crisprme`).
- **Disk full**: check available space with `df -h .` before starting; the full bundle needs ~410 GB.

### 2c. What the setup command produces

> [!IMPORTANT]
> **`setup` and `download --what all` install DIFFERENT annotation bundles.** `setup`
> writes `Annotations/dhs+encode+gencode.hg38.bed.gz`
> (`PostProcess/setup_legacy_database.py:512`); `download --what all` writes
> `Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz`, which is the file the
> example searches below pass. A `--annotation` path that does not exist is **fatal**
> (`crisprme.py:1809`), so on a `setup`-only install either substitute the name above
> or fetch the newer bundle with `crisprme.py download --what annotations`.


When `setup` finishes, your working directory holds everything a search needs — `Genomes/hg38/`, `Annotations/`, `PAMs/`, the per-dataset variant folders `VCFs/hg38_1000G/` and `VCFs/hg38_HGDP/`, `samplesIDs/`, and two **combined config files that are generated for you and already span both default datasets**:

- `vcf.config.txt` — lists the variant folders to search; after the default setup it contains **both** `hg38_1000G` and `hg38_HGDP` (one per line), so a single `complete-search --vcf vcf.config.txt` searches 1000G **and** HGDP together and combines their results.
- `samplesIDs.config.txt` — the matching per-dataset sample-ID files, in the same order.

You never have to merge these by hand — that is what "combine everything" means here. To search only one dataset, point `--vcf`/`--samplesID` at a config listing just that folder (see Section 4, Step 3).

### 2d. Faster downloads via HuggingFace (optional)

`setup` tries the HuggingFace data repo first for a single chromosome's FASTA, the VCFs and the two sample-ID files, but of these files the default repo holds only two: the unpacked chr22 FASTA, which `setup --chrom chr22` takes from it, and the 1000 Genomes sample-ID file. Everything else comes from its original source, which can be slow: the genome from UCSC (the whole assembly, or any single chromosome but chr22), the VCFs from the EBI and Sanger FTP servers, and the HGDP sample-ID file and the annotations from the CRISPRme GitHub repository. When the data has been published to a HuggingFace dataset repository, you can instead fetch it over HF's CDN with the `download` command — typically much faster, and resumable:

```bash
# reference bundle in one shot: genome + annotations + PAMs + sample-ID files
crisprme.py download --what all --path "$CRISPRME_DIR"

# variant-aware search: fetch a prebuilt variant index (with the Dictionaries of its panel and
# genotype store, fetched once per panel: sample-level / named carriers, no raw VCFs needed)
crisprme.py download --what index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP --path "$CRISPRME_DIR"
```

The default repository is `lucapinello/crisprme-data`; override it with `--hf-repo <org/name>` or the `CRISPRME_HF_REPO` environment variable. FASTA is decompressed automatically after download. The default repo hosts the reference bundle + the source VCFs of its three variant panels (`download --what vcf --dataset <name>` fetches `hg38_HGDP1kGP`, `hg38_HPRC` or `hg38_mega` into `VCFs/<name>/`; its `hg38_HPRC` is HPRC graph v2.0, the input of 2.8.1's archives, and the normalised v2.1 VCFs that 2.10.0's HPRC index reads are `build-inputs/hg38_HPRC/` of `lucapinello/crisprme_plus_indices`, which no `download` fetches) + the prebuilt indexes and `build-inputs/` kits of CRISPRme 2.8.1 (index format 1). The indexes of 2.10.0 (index format 2), each panel's Dictionaries and genotype store, and the `build-inputs/` enrichment kits of the three panels (`hg38_HGDP1kGP`, `hg38_HPRC`, `hg38_mega`) are in `lucapinello/crisprme_plus_indices`, where `download --what index` and `download --what build-inputs` look by themselves ([`docs/PRECOMPUTED_INDEXES.md`](PRECOMPUTED_INDEXES.md)). For any other dataset, place its VCFs under `VCFs/<dataset>/` yourself (the `setup` path above), or point `--hf-repo` at a repo that hosts a `vcfs/<dataset>/` folder.

---

## Section 3. Run a search

*This is the everyday workflow. Everything from here is fast and lightweight.*

> **Before running any search**, ensure the CRISPRme environment is active: `mamba activate crisprme`
> (the source build creates env `crisprme`; Docker users skip activation).

### 3a. Choose a PAM file

The setup command pre-creates PAM files for 18 common nucleases in `PAMs/` (`download --what pams` fetches the hosted ones, with the default one). The examples in this guide use the default SpCas9 file (matching the default NRR index; NRR is the default PAM since 2.10.0, NRG before):

```
PAMs/20bp-NRR-SpCas9.txt
```

Contents:

```
NNNNNNNNNNNNNNNNNNNNNRR 3
```

The 20 leading `N`s define the spacer length; `NRR` is the PAM sequence (SpCas9 NGG, NAG, NGA and NAA); `3` is the PAM length in bp. An NRR index serves an NGG, NAG, NRG or NGA search too: the search prunes it to that PAM by itself. To see all available files, run `ls PAMs/`. For a nuclease not covered, see Section 5 to create a custom PAM file.

### 3b. Write a guide file

Create a plain text file with one guide RNA sequence per line. Each sequence is the spacer followed by `N`s to pad out the PAM (one `N` per PAM nucleotide).

```bash
# EDIT THIS: replace the sequence with your guide
GUIDE_SEQ="CTAACAGTTGCTTTTATCACNNN"
GUIDE_FILE="sg1617_guide.txt"

printf '%s\n' "$GUIDE_SEQ" > "$GUIDE_FILE"
```

For multiple guides, add one sequence per line.

### 3c. Run the search

The setup command creates a combined config file (`vcf.config.txt`) that includes both 1000G and HGDP. Use it directly in the search command:

```bash
# EDIT THESE: set your guide file and output folder name
GUIDE_FILE="sg1617_guide.txt"
OUTPUT_NAME="sg1617_search_1"

crisprme.py complete-search \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --guide "$GUIDE_FILE" \
  --vcf vcf.config.txt \
  --samplesID samplesIDs.config.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --mm 4 \
  --bDNA 1 \
  --bRNA 1 \
  --merge 3 \
  --output "$OUTPUT_NAME" \
  --thread 16
```

Results will be written to `Results/$OUTPUT_NAME/`.

The example above uses `--mm 4 --bDNA 1 --bRNA 1`; the default `--max-total-edits` is **6**, so those 4 mismatches + 1 DNA + 1 RNA bulge fit within the overall budget without raising it.

> Whole-genome searches take several hours. Run inside `tmux` or `screen` so the job continues if your connection drops.

To search against only one dataset (1000G or HGDP), create a single-line config file and pass it instead:

```bash
printf 'hg38_1000G\n'              > vcf.config.1000G.txt
printf 'hg38_1000G.samplesID.txt\n' > samplesIDs.config.1000G.txt
```

Then substitute `vcf.config.1000G.txt` and `samplesIDs.config.1000G.txt` for the `--vcf` and `--samplesID` flags.

### 3d. Run another search

The first search builds subfolders in `Genomes/`, `genome_library/`, and `Dictionaries/`. Some parameter changes (PAM, VCF, bulge count) will trigger rebuilds; see Appendix A1 for the full breakdown. To search a new guide, only `--guide` and `--output` need to change:

```bash
# EDIT THESE: set your guide file and output folder name
GUIDE_SEQ="GAGTCCGAGCAGAAGAAGAANNN"
GUIDE_FILE="sg_other_guide.txt"
OUTPUT_NAME="sg_other_search_1"

printf '%s\n' "$GUIDE_SEQ" > "$GUIDE_FILE"

# Rerun — no re-download, no re-index
crisprme.py complete-search \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --guide "$GUIDE_FILE" \
  --vcf vcf.config.txt \
  --samplesID samplesIDs.config.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --mm 4 \
  --bDNA 1 \
  --bRNA 1 \
  --merge 3 \
  --output "$OUTPUT_NAME" \
  --thread 16
```

### 3e. Directory structure after completing Section 3

This is exactly what you should see on disk after running both example searches above:

```
my_crisprme_run/
├── Annotations/
│   ├── dhs+encode+gencode.hg38.bed.gz        # setup's bundle (download --what all
│   │                                         #   writes dhs+encode_screenv4+gencode+cosmic instead)
│   └── gencode.protein_coding.bed.gz
├── Dictionaries/                            # populated after first search, reused after
├── Genomes/                                 # populated further on first search
│   └── hg38/
│       ├── chr1.fa
│       ├── chr2.fa
│       └── ...                              # chr3–chrY + unplaced scaffolds
├── genome_library/                          # populated after first search, reused after
├── PAMs/
│   ├── 20bp-NGG-SpCas9.txt
│   ├── 20bp-NGC-SpCas9.txt
│   └── ...                                  # 18 PAM files total (see Section 3a)
├── Results/
│   ├── sg1617_search_1/
│   └── sg_other_search_1/
├── samplesIDs/
│   ├── hg38_1000G.samplesID.txt
│   └── hg38_HGDP.samplesID.txt
├── VCFs/
│   ├── hg38_1000G/
│   │   ├── ALL.chr1.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
│   │   ├── ALL.chr2.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
│   │   └── ...                              # chr3–chrX (23 files total)
│   └── hg38_HGDP/
│       ├── hgdp_wgs.20190516.full.chr1.vcf.gz
│       ├── hgdp_wgs.20190516.full.chr2.vcf.gz
│       └── ...                              # chr3–chrX (23 files total)
├── samplesIDs.config.txt
├── sg1617_guide.txt
├── sg_other_guide.txt
└── vcf.config.txt
```

---

## Section 3.5. Prebuild, reuse, and share the reference index

Bulge-enabled searches need a CRISPRitz **index** of the reference genome. By default `complete-search` builds it on the first run — into `genome_library/<guide>-<PAM>_<bulges+1>_<genome>` (`<PAM>-<guide>_…` for a 5′ PAM; e.g. `20-NRR_3_hg38`) — and silently reuses it on later runs from the same working directory (that is why "Run another search" in Section 3d is fast: *no re-index*). Three commands let you control this explicitly, which matters for batch jobs, shared clusters, and skipping the build entirely.

### Build the index once, ahead of time

`build-index-only` builds exactly that index **without** running a search — handy on a large machine, or before launching a batch of jobs:

```bash
crisprme.py build-index-only \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --bDNA 1 --bRNA 1 \
  --thread 16 \
  --path "$CRISPRME_DIR"
```

Pass the **same** `--genome`, `--pam`, `--bDNA`, `--bRNA` you will use in `complete-search`, so the folder name matches and the search reuses it. (Zero-bulge searches need no index and this command will say so.)

Add `--vcf <folder> --samplesID <listing>` to also pre-build the **variant-aware** index (genome enrichment + SNP/indel indexes). With `--samplesID` the build additionally emits the dict-less Tier-0 registry + Tier-1 genotype tiers and, for a merged panel, the combined `samplesIDs/<vcf>.samplesID.txt` list — so the built index is self-complete for the fast post-analysis path (see `docs/PRECOMPUTED_INDEXES.md`). Without `--samplesID` you get a dicts-only index (no tiers).

```bash
crisprme.py build-index-only \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --bDNA 2 --bRNA 2 \
  --vcf VCFs/hg38_HGDP1kGP \
  --samplesID samplesIDs.config.txt \
  --thread 16 \
  --path "$CRISPRME_DIR"
```

### Point a search at a prebuilt (or shared) index

`--index-path` tells `complete-search` to look for the reference index in a specific library instead of building one under the working directory. If a matching index isn't there, the run **fails fast with a clear message** (rather than silently rebuilding) — which is what you want on a read-only shared mount:

```bash
crisprme.py complete-search \
  ... \
  --index-path /shared/crisprme/genome_library
```

### Share indexes via HuggingFace

Publish a locally built index so other machines (or collaborators) can skip the build entirely:

```bash
# upload — needs an HF write token: export HF_TOKEN=...  (never commit it)
crisprme.py publish-index --index genome_library/20-NRR_3_hg38

# elsewhere: download it straight into genome_library/
crisprme.py download --what index --index-name 20-NRR_3_hg38 --path "$CRISPRME_DIR"
```

Then run the search with `--index-path "$CRISPRME_DIR/genome_library"` (or simply from `$CRISPRME_DIR`) and it reuses the downloaded index. The index folder name encodes the PAM, bulge count and genome, so an index is only valid for a matching `--genome`/`--pam`/`--bDNA`/`--bRNA`.

### Scoring backend (CPU / GPU)

Every off-target is scored with **CFD** plus the **CRISPR-Bulge** machine-learning model (Yaish & Orenstein, *NAR* 2024). Pass `--compute-backend {cpu,cuda,metal}` to `complete-search` to select where CRISPR-Bulge runs (`cpu` is the default; `cuda` uses an NVIDIA GPU, `metal` an Apple-Silicon GPU; `gpu`/`auto` are accepted as aliases). CRISPR-Bulge runs in a dedicated **`cbulge` conda environment** that is provisioned automatically on first use; manage it explicitly with `crisprme.py scorer-env` (e.g. `crisprme.py scorer-env create`, `crisprme.py scorer-env check`, `crisprme.py scorer-env doctor`).

---

## Section 4. Add a new VCF dataset

*Use this section whenever you want to run searches against a cohort not included in the default setup. Adding any new dataset follows the same four steps every time. The 1000 Genomes 2021 high-coverage dataset (3,202 samples, phased, GRCh38/hg38) is used as a worked example throughout.*

Adding a new dataset requires four things: the per-chromosome VCF files, a samplesIDs metadata file, and two short config files that tell CRISPRme where to find them.

**Prerequisite.** This section assumes you have already set up the reference genome and annotations (Section 2, or `crisprme.py download --what all`). A new VCF dataset is searched *against* that existing `Genomes/hg38/` reference — you do not re-download the genome to add a cohort.

**File naming requirement.** CRISPRme identifies the chromosome of each VCF by splitting the filename on `.` and looking for a segment that starts with `chr`. Your filenames must follow this pattern — the chromosome label must be its own dot-separated segment, e.g. `MyCohort.chr1.vcf.gz` or `ALL.chr1.filtered.vcf.gz`. A filename like `MyCohort_chr1.vcf.gz` (chromosome embedded inside an underscore-delimited prefix) will not work.

---

### Step 1. Place your VCF files

Create a subdirectory under `VCFs/` named after your dataset. Place one bgzipped `.vcf.gz` file per chromosome inside it. A `.tbi`/`.csi` beside each VCF is fine and useful.

```bash
mkdir -p VCFs/MyCohort
# copy or symlink your per-chromosome bgzipped VCF files here
# filenames must have the chromosome as a standalone dot-separated segment:
#   MyCohort.chr1.vcf.gz  ✓
#   MyCohort_chr1.vcf.gz  ✗  (chromosome embedded in prefix — will not work)
```

The subdirectory name (`MyCohort` here) becomes the dataset identifier used in config files and results output.

### Step 2. Place a samplesIDs file

Create a tab-separated file in `samplesIDs/` with a header line and four columns: `#SAMPLE_ID`, `POPULATION_ID`, `SUPERPOPULATION_ID`, `SEX` (values: `male` or `female`).

```
#SAMPLE_ID	POPULATION_ID	SUPERPOPULATION_ID	SEX
NA12878	CEU	EUR	female
HG00096	GBR	EUR	male
```

```bash
cp /path/to/my_samples_metadata.txt samplesIDs/samplesIDs.MyCohort.txt
```

### Step 3. Create config files

Two one-line config files tell CRISPRme which VCF directory and samplesIDs file to use:

```bash
printf 'MyCohort\n'                  > vcf.config.MyCohort.txt
printf 'samplesIDs.MyCohort.txt\n'   > samplesIDs.config.MyCohort.txt
```

The value in `vcf.config` must exactly match the subdirectory name under `VCFs/`.
The value in `samplesIDs.config` must exactly match the filename under `samplesIDs/`.

### Step 4. Run the search

```bash
crisprme.py complete-search \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --guide sg1617_guide.txt \
  --vcf vcf.config.MyCohort.txt \
  --samplesID samplesIDs.config.MyCohort.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --mm 4 \
  --bDNA 1 \
  --bRNA 1 \
  --merge 3 \
  --output sg1617_MyCohort_search_1 \
  --thread 16
```

To search multiple datasets simultaneously, list each on its own line in a combined config file:

```bash
printf 'hg38_1000G\nMyCohort\n'                                      > vcf.config.combined.txt
printf 'hg38_1000G.samplesID.txt\nsamplesIDs.MyCohort.txt\n'         > samplesIDs.config.combined.txt
```

---

### Worked example: 1000 Genomes 2021 high-coverage dataset

The updated 1KG 2021 release (3,202 samples, eagle2/shapeit2-duohmm phased, GRCh38) is a direct upgrade over the legacy 1KG dataset included in the default setup.

> **Read before downloading — one prep step, one resolved issue.**
>
> **chrX haploid genotypes — RESOLVED in 2.7.8.**
> The 2021 release uses eagle2 phasing for chrX, which stores hemizygous male genotypes as bare `0` or `1` (no `|` separator) rather than the diploid `0|0`/`0|1`/`1|1` encoding used for autosomes. CRISPRme+ 2.7.8 handles this with PAR-aware ploidy (non-PAR males treated as haploid), so the earlier "chr1–22 only, drop the chrX VCF" workaround is **no longer needed** — you may include the chrX VCF.
>
> **Raw FTP filenames do not follow CRISPRme naming conventions.**
> The FTP files are named `CCDG_14151_B01_GRM_WGS_2020-08-05_chr1.filtered...vcf.gz`. The chromosome is embedded inside the first underscore-delimited segment rather than appearing as its own dot-separated element.
> **Prep: rename the files after downloading (Step 2 below).**

**Step 1 — Download the phased VCFs (chr1–22 + chrX)**

*Approximate download size: ~20 GB. Run inside `tmux` or `screen`. (chrX is now safe to include — see the resolved-issue note above. Note the chrX file uses the `eagle2-phased.v2` suffix, not the autosomes' `shapeit2-duohmm-phased`, so it is fetched separately below.)*

```bash
BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased"

mkdir -p VCFs/hg38_1000G_2021
# chr1 to chr22 (a brace list: zsh, the default shell of macOS, does not split an unquoted $VAR)
for chrom in chr{1..22}; do
    wget -c "${BASE_URL}/CCDG_14151_B01_GRM_WGS_2020-08-05_${chrom}.filtered.shapeit2-duohmm-phased.vcf.gz" \
         -O "VCFs/hg38_1000G_2021/CCDG_14151_B01_GRM_WGS_2020-08-05_${chrom}.filtered.shapeit2-duohmm-phased.vcf.gz"
done

# chrX uses a different suffix (eagle2-phased.v2)
wget -c "${BASE_URL}/CCDG_14151_B01_GRM_WGS_2020-08-05_chrX.filtered.eagle2-phased.v2.vcf.gz" \
     -O "VCFs/hg38_1000G_2021/CCDG_14151_B01_GRM_WGS_2020-08-05_chrX.filtered.eagle2-phased.v2.vcf.gz"
```

**Step 2 — Rename files for CRISPRme compatibility**

```bash
cd VCFs/hg38_1000G_2021
for f in CCDG_*.vcf.gz; do
    mv "$f" "${f/CCDG_14151_B01_GRM_WGS_2020-08-05_/1KG_2021.}"
done
cd ../..
```

Files are now named `1KG_2021.chr1.filtered.shapeit2-duohmm-phased.vcf.gz`, etc., with the chromosome as a standalone segment.

**Step 3 — Prepare the samplesIDs file**

```bash
wget -q -O /tmp/1kg_3202_ped.txt \
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"

# File is space-delimited: FamilyID SampleID FatherID MotherID Sex Population Superpopulation
# Sex: 1 = male, 2 = female
awk 'BEGIN{OFS="\t"} NR==1{print "#SAMPLE_ID","POPULATION_ID","SUPERPOPULATION_ID","SEX"; next}
     {sex=($5==1?"male":"female"); print $2,$6,$7,sex}' /tmp/1kg_3202_ped.txt \
    > samplesIDs/hg38_1000G_2021.samplesID.txt
```

Spot-check the result:

```bash
head -3 samplesIDs/hg38_1000G_2021.samplesID.txt
# expect 3203 lines (header + 3202 samples)
wc -l samplesIDs/hg38_1000G_2021.samplesID.txt
```

**Step 4 — Create config files and run the search**

```bash
printf 'hg38_1000G_2021\n'                    > vcf.config.1KG2021.txt
printf 'hg38_1000G_2021.samplesID.txt\n'      > samplesIDs.config.1KG2021.txt
```

```bash
# EDIT THESE: set your guide file and output folder name
GUIDE_FILE="sg1617_guide.txt"
OUTPUT_NAME="sg1617_1KG2021_search_1"

crisprme.py complete-search \
  --genome Genomes/hg38 \
  --pam PAMs/20bp-NRR-SpCas9.txt \
  --guide "$GUIDE_FILE" \
  --vcf vcf.config.1KG2021.txt \
  --samplesID samplesIDs.config.1KG2021.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --mm 4 \
  --bDNA 1 \
  --bRNA 1 \
  --merge 3 \
  --output "$OUTPUT_NAME" \
  --thread 16
```

To search the legacy 1KG dataset (from Section 2) and the 2021 dataset together:

```bash
printf 'hg38_1000G\nhg38_1000G_2021\n'                                      > vcf.config.1KG_both.txt
printf 'hg38_1000G.samplesID.txt\nhg38_1000G_2021.samplesID.txt\n'          > samplesIDs.config.1KG_both.txt
```

---

## Section 5. Add a new PAM / nuclease

*Use this section when you want to search with a nuclease not covered by the pre-created PAM files in Section 3a.*

### 5a. Write the PAM file

PAM files define the spacer length and PAM sequence. The format is:

```
<spacer_Ns><PAM_sequence> <PAM_length_in_bp>
```

Example for SpCas9 (20 bp spacer, NGG PAM):

```bash
printf 'NNNNNNNNNNNNNNNNNNNNNGG 3\n' > PAMs/20bp-NGG-SpCas9.txt
```

The 20 leading `N`s define the spacer length; `NGG` is the PAM; `3` is the PAM length in bp. For 5' PAM nucleases (e.g. Cas12a), the PAM bases come first and the position index is negative (e.g. `TTTV` + 20 `N`s with index `-4`). See `docs/INPUT_FORMATS.md` for the full PAM-file specification, including the filename convention (`<length>-<motif>-<Cas>.txt`) and the one-motif-per-file rule.

> **Note (historical — bulges + partially-degenerate odd-length PAMs).** A partially-degenerate IUPAC motif of **odd** length (e.g. `WTN`, and the default `NRR`, as `NRG` before) combined with bulges could trigger a crash (heap corruption, issue #105) in *older* CRISPRitz engines. The fix ships in the CRISPRitz engine CRISPRme+ pins (v2.10.0) on every install surface (Docker, source build, Bioconda `crispritz >=2.10.0,<2.11`), so the crash **cannot occur** on a supported CRISPRme+ install and no runtime warning is emitted. If you deliberately run CRISPRme against an older, unpinned CRISPRitz and hit this, either add one base to make the motif even-length or reduce bulges to 0.

If a **reference** index for a new PAM does not yet exist, the command-line search builds it on demand from the shipped genome. A **variant-aware** search (with `--vcf`) needs the dataset's dictionaries first: download a prebuilt index, or build it once with `crisprme.py build-index-only` (see Section 3.5); otherwise it stops with guidance to do so. With those in place, an index for another PAM or bulge budget that is not installed is built by the search from the dataset's VCFs (or its enriched genome, from the build-inputs kit); with neither here, the search stops and names the variant indexes installed. (The **web interface** offers a variant panel only the bulges its installed variant index supports: with none, only a 0-bulge search, whose first run prepares the variant genome and the index of its indels from the panel's VCF files, one per chromosome (since 2.10.0 a search without bulges scans the variant genome and builds no index of it). Build the index first, in Settings under "Build an index locally", to search the panel with bulges, or at all for a panel added as a single multi-chromosome VCF file, which only that build splits per chromosome.)

> **New PAM on a shipped variant dataset?** To build a different PAM against the released re-phased **HGDP+1kGP**, phased **HPRC** or sites-only **mega** data without re-deriving the variants, use the published build inputs (a fast enriched-genome kit, or the source VCFs) — see [`docs/PRECOMPUTED_INDEXES.md` → *Building a new-PAM index for a published dataset*](PRECOMPUTED_INDEXES.md#building-a-new-pam-index-for-a-published-dataset-hgdp1kgp-hprc-mega).

### 5b. Run the search

Build the variant-aware index for your new PAM **once** (a variant index is never built on the fly), then search against it with `--index-path`. Building takes as long as a full run from scratch; later searches with the same index reuse it. See Appendix A1 for what gets cached and when.

```bash
# EDIT THESE
# replace with your new PAM file
PAM_FILE="PAMs/20bp-NRR-SpCas9.txt"
GUIDE_FILE="my_guide.txt"
OUTPUT_NAME="my_search_1"

# 1) build the variant-aware index for this PAM (once)
crisprme.py build-index-only \
  --genome Genomes/hg38 \
  --pam "$PAM_FILE" \
  --vcf vcf.config.txt \
  --samplesID samplesIDs.config.txt \
  --bDNA 1 --bRNA 1 --thread 16

# 2) run the search against the prebuilt index
crisprme.py complete-search \
  --genome Genomes/hg38 \
  --pam "$PAM_FILE" \
  --guide "$GUIDE_FILE" \
  --vcf vcf.config.txt \
  --samplesID samplesIDs.config.txt \
  --annotation Annotations/dhs+encode_screenv4+gencode+cosmic.hg38.bed.gz \
  --gene_annotation Annotations/gencode.protein_coding.bed.gz \
  --mm 4 \
  --bDNA 1 \
  --bRNA 1 \
  --merge 3 \
  --index-path genome_library \
  --output "$OUTPUT_NAME" \
  --thread 16
```

---

## Appendix

### A1. What CRISPRme writes and when

CRISPRme writes to four directories during a search. Subfolders are created automatically on first use and reused on subsequent runs — nothing needs to be deleted manually. The tables below show exactly which parameters determine each subfolder name.

**`Genomes/`**

| Subfolder | Written when | Depends on |
|---|---|---|
| `{ref}/` | Section 2 setup only | `--genome` |
| `{ref}+{vcf}/` | First search with this ref + VCF | `--genome`, `--vcf` |
| `{ref}+{vcf}_INDELS/` | First search with this ref + VCF | `--genome`, `--vcf` |

**`genome_library/`**

| Subfolder | Written when | Depends on |
|---|---|---|
| `{guide}-{pam}_{bulge}_{ref}/` | First search with this PAM + bulge + ref | `--pam`, `--bDNA`/`--bRNA`, `--genome` |
| `{guide}-{pam}_{bulge}_{ref}+{vcf}/` | First search with this PAM + bulge + ref + VCF | `--pam`, `--bDNA`/`--bRNA`, `--genome`, `--vcf` |
| `{guide}-{pam}_{bulge}_{ref}+{vcf}_INDELS/` | First search with this PAM + bulge + ref + VCF | `--pam`, `--bDNA`/`--bRNA`, `--genome`, `--vcf` |

Where `{pam}` is the PAM sequence extracted from the PAM file (e.g. `NGG` for SpCas9), `{guide}` the guide length it is built for (the PAM file's `N`s: `20`), before the PAM for a PAM on the 3′ side of the guide and after it for one on the 5′ side (`TTTV-23_…` for Cas12a), and `{bulge}` = `max(--bDNA, --bRNA) + 1` (e.g. `--bDNA 1 --bRNA 1` → `2`). An index of the older name `{pam}_{bulge}_{ref}` (a download, or one an earlier release built) is used as it is. The reference-only index (`{guide}-{pam}_{bulge}_{ref}/`) is shared across all VCF datasets. `--mm` does not affect any folder name and never triggers reindexing.

**`Dictionaries/`**

| Subfolder | Written when | Depends on |
|---|---|---|
| `dictionaries_{vcf}/` | First search with this VCF | `--vcf` |
| `log_indels_{vcf}/` | First search with this VCF | `--vcf` |

Dictionaries depend only on the VCF dataset name and are reused regardless of PAM, bulge count, or mismatch count.

**`Results/`**

| Subfolder | Written when | Depends on |
|---|---|---|
| `{name}/` | Every search | `--output` (must be a new, empty name) |

Everything else (`--guide`, `--mm`, `--annotation`, `--merge`, `--thread`, `--samplesID`) affects only what is written inside `Results/{name}/` and never triggers new folders in the other three directories.

### A2. What crisprme.py setup does, step by step

Each operation the setup command performs, for users who need to debug, customize, or run pieces manually.

### A2a. Create the working directory structure

```bash
mkdir -p Genomes VCFs Annotations PAMs Dictionaries genome_library Results samplesIDs
```

All subsequent commands must be run from inside this working directory. CRISPRme writes all output relative to it.

### A2b. Download the hg38 reference genome

**Full genome (default):** downloads the complete hg38 assembly from UCSC (~900 MB compressed) and unpacks it as one uncompressed FASTA per chromosome. The archive MD5 is verified before extraction to catch truncated downloads. Existing chromosomes that pass the integrity check are skipped on re-runs.

**Single chromosome (`--chrom chrN`):** downloads only that chromosome, to `Genomes/hg38_chrN/chrN.fa`. It tries the HuggingFace data repo first (see Section 2d), and the default repo holds the unpacked FASTA of chr22 only: `--chrom chr22` takes `chr22.fa` from it as is; for any other chromosome it downloads `chrN.fa.gz` from the UCSC per-chromosome endpoint and unpacks it. Use this for testing before committing to the full download.

Expected result: `Genomes/hg38/` (full) or `Genomes/hg38_chrN/` (single-chrom) containing one `.fa` file per downloaded chromosome.

### A2c. Download variant VCFs (1000G and HGDP)

Both datasets are always downloaded together. For each chromosome in scope:

- **1000 Genomes Phase 3** — biallelic SNV and INDEL calls on GRCh38 from the EBI FTP (~16 GB total). Per-file MD5 verification; corrupt or incomplete files are deleted and re-downloaded on the next run.
- **HGDP** — Human Genome Diversity Project whole-genome sequencing from the Sanger FTP (~390 GB total). Same MD5 verification.

Expected result: `VCFs/hg38_1000G/` and `VCFs/hg38_HGDP/` each containing 23 `.vcf.gz` files (chr1–22 + chrX) for a full run, or one file each for a single-chromosome run.

### A2d. Download samplesIDs metadata

Downloads pre-built sample metadata files (sample ID → population → superpopulation → sex) for both datasets and stores them with standardised names:

- `samplesIDs/hg38_1000G.samplesID.txt`
- `samplesIDs/hg38_HGDP.samplesID.txt`

### A2e. Download and prepare annotation files

Downloads two annotation archives from the CRISPRme GitHub repository, extracts them, and bgzip-compresses the result:

- `Annotations/gencode.protein_coding.bed.gz` — GENCODE protein-coding gene annotations
- `Annotations/dhs+encode+gencode.hg38.bed.gz` — DHS + ENCODE + GENCODE functional annotation (`download --what all` installs the newer `dhs+encode_screenv4+gencode+cosmic` bundle instead)

Each file is checked with MD5 before downloading; if it already exists and passes, the download is skipped.

### A2f. Write config files

Writes two config files in the working directory that point to the downloaded datasets. These are always (re-)written on every setup run:

```
vcf.config.txt
    hg38_1000G
    hg38_HGDP

samplesIDs.config.txt
    hg38_1000G.samplesID.txt
    hg38_HGDP.samplesID.txt
```

### A2g. Write PAM files

Writes PAM definition files for all supported nucleases to `PAMs/`, each over a file of the same name (a PAM file of your own needs a name of its own). Those that CRISPRme also ships in `PAMs/` (`20bp-NGG-SpCas9.txt`, `20bp-NRG-SpCas9.txt`, `20bp-NRR-SpCas9.txt`, `22bp-NNGRRN-SaCas9.txt`) hold what the shipped ones hold. The full set written by setup is:

- `20bp-NGG-SpCas9.txt`
- `20bp-NGC-SpCas9.txt`
- `20bp-NGK-SpCas9.txt`
- `20bp-NRG-SpCas9.txt`
- `20bp-NRR-SpCas9.txt` (the default since 2.10.0)
- `20bp-NRCH-SpCas9.txt`
- `20bp-NNGT-SpCas9.txt`
- `20bp-NAA-iSpyMacCas9.txt`
- `22bp-NNGRRN-SaCas9.txt`
- `TTCN-20bp-CasX.txt`
- `TTTV-20bp-Cas12a.txt`
- `TTTV-21bp-Cas12a.txt`
- `TTTV-23bp-Cas12a.txt`
- `TTTV-25bp-AsCas12a.txt`
- `18bp-NNN-NO_PAM.txt`
- `20bp-NNN-NO_PAM.txt`
- `21bp-NNN-NO_PAM.txt`
- `23bp-NNN-NO_PAM.txt`

---

For full documentation see the [CRISPRme GitHub repository](https://github.com/pinellolab/crisprme-plus).
