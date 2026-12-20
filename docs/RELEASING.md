> ⚠️ **CRISPRme+ release model.** Two channels, both live:
> 1. **Docker** *(live)* — a source-built multi-arch image published on version tags by
>    `.github/workflows/docker-multiarch.yml` (needs the `DOCKERHUB_USERNAME` / `DOCKERHUB_TOKEN`
>    repo secrets). It builds **CRISPRitz 2.10.0 + CRISPRme from source**; the version lives in
>    `crisprme.py` (there is **no** `ARG crisprme_version`).
> 2. **Conda / Bioconda** *(live)* — the Bioconda `crisprme` recipe has built CRISPRme+ on
>    **Python 3.11** from `pinellolab/crisprme-plus` tags since 2.7.9 (the 2.1.x line stays
>    available as `crisprme=2.1.14`). Per release: when the CRISPRitz pin moves, bump the
>    `crispritz` recipe first, then the `crisprme` recipe: version, sha256 of the tag tarball,
>    and its `crispritz` pin. The two share their major.minor ([Version policy](#version-policy)
>    below), so CRISPRme X.Y.z pins `crispritz >=X.Y.0,<X.(Y+1)`: for 2.10.0,
>    `crispritz >=2.10.0,<2.11`. CRISPRitz 2.10.0 writes index format 2 and codes every allele of
>    a split multi-allelic site (the four-allele symbol Q); a change of either is a breaking
>    change, which bumps the minor of both. A `crispritz` recipe of a new minor carries the guard
>    `run_constrained: - crisprme >=X.Y.0` ([Version policy](#version-policy)). CRISPRme 2.8.1,
>    released before the policy, reads index format 1 only: its build 1 pins
>    `crispritz >=2.9.1,<2.10`, where build 0, the autobump bot's, kept 2.8.0's unbounded
>    `crispritz >=2.9.0`. With a bare `>=` the solver installs the newest engine beside the
>    release, an engine it was never tested on. Check the result like a user: a fresh Miniforge,
>    `conda create -n crisprme crisprme=X.Y.Z python=3.11`, then `crisprme.py scorer-env create`
>    and `scorer-env doctor`.
>
> The sections below have been corrected for this model: the image is built from source, so the
> Dockerfile pins **CRISPRitz** (`ARG crispritz_ref`) and never CRISPRme's own version.

# Releasing CRISPRme

This guide explains how a maintainer cuts a new CRISPRme release and keeps the
three published artifacts — the **GitHub release**, the **Docker image**, and the
**Bioconda package** — in sync. For an automated, step-by-step assistant version,
see the `release-crisprme` Claude Code skill (`.claude/skills/release-crisprme/SKILL.md`);
this document is the human-readable counterpart.

## Using the release skill (Claude Code)

Day to day, the easiest way to cut a release is the `release-crisprme` skill from
a Claude Code session opened at the repo root:

1. **Prerequisites (one-time / per-release):** `main` is green and up to date,
   `gh` is authenticated, and the `DOCKERHUB_USERNAME` / `DOCKERHUB_TOKEN`
   repository secrets are set (they are, so the multi-arch image publishes on the release
   tag).
2. **Invoke it:** type `/release-crisprme`, or just ask in plain language, e.g.
   *"release CRISPRme 2.10.0"*. The skill then walks the whole flow:
   - pre-flight version-consistency check across `crisprme.py`, the git tag and the
     Bioconda recipe, plus the CRISPRitz pin and the header comment in the `Dockerfile`,
     the CRISPRitz tag it names, and the files of `test/` a released package reads from
     `main`;
   - once CRISPRitz's tag exists, remove the engine pin of a pull request's CI, the three lines
     marked `(remove at release)`;
   - move `CHANGELOG.md` `[Unreleased]` into the new version;
   - bump the version (`scripts/prepare_release.py X.Y.Z` edits `crisprme.py`; the release
     the `Dockerfile`'s header comment names is bumped by hand);
   - create the GitHub release/tag `vX.Y.Z` — this triggers the multi-arch Docker
     publish automatically;
   - update the Bioconda recipe (autobump PR or a manual PR) with the tarball
     `sha256` and `build.number: 0`, once CRISPRitz's recipe of the release's minor, with its
     guard, is merged;
   - verify GitHub, Docker, and Bioconda all report `X.Y.Z`.
3. It **pauses before anything irreversible** (creating the public tag/release)
   so you can confirm first.

The rest of this document is the manual, step-by-step version of exactly what the
skill automates — use it if you prefer to run the commands yourself, or if the
skill isn't available.

## Version policy

CRISPRme+ and CRISPRitz, its search engine, are released together and **share their
major.minor**: CRISPRme 2.10.z runs on CRISPRitz 2.10.z, then 2.11 on 2.11, and so on (Luca,
2026-11-07). Patch numbers are independent: a CRISPRme 2.10.2 may run on a CRISPRitz 2.10.0.

- **CRISPRme X.Y.z requires CRISPRitz X.Y.\***. The Bioconda `crisprme` recipe pins
  `crispritz >=X.Y.0,<X.(Y+1)` (for 2.10.z, `crispritz >=2.10.0,<2.11`), the Dockerfile's
  `ARG crispritz_ref` and `install_from_source.sh`'s `CRISPRITZ_REF` default name the CRISPRitz
  X.Y tag the release was tested with (`v2.10.0`), and `crisprme.py --version` and
  `crispritz.py version` read X.Y alike.
- **A breaking change in either package bumps the minor of both**: an index format, the
  enricher's output (the variant genome, the dictionaries, the indel log), a command line or a
  file one package reads of the other. A user can then tell at a glance which versions go
  together, and an index records the CRISPRitz that wrote it (`.index_meta.json`).
- **A patch of one package moves only that package's patch number**, and needs no release of
  the other while it keeps both packages' interfaces.
- **When CRISPRitz gets a patch, the pins** (decision D5, Luca, 2026-11-08): the Docker image
  (`ARG crispritz_ref`) and `install_from_source.sh` (`CRISPRITZ_REF`) pin the exact CRISPRitz
  tag the release was tested with (a CRISPRme release tested on CRISPRitz 2.10.1 builds
  `v2.10.1`). The Bioconda range stays `crispritz >=X.Y.0,<X.(Y+1)`: its lower bound moves up
  only when a CRISPRitz patch fixes something CRISPRme depends on, and then to that patch
  (`>=2.10.1,<2.11`). So the recipe's lower bound can be below `crispritz_ref`, never above it,
  and both stay within X.Y.
- **The Bioconda guard.** A release that moves the minor releases CRISPRitz first, and the
  `crispritz` recipe of the new minor carries `run_constrained: - crisprme >=X.Y.0` (for 2.10.0,
  `crisprme >=2.10.0`). The crisprme builds made before the policy do not cap crispritz (2.7.9,
  2.8.0 and 2.8.1 build 0 ask for `crispritz >=2.9.0`), so without the guard a new install of one
  of them, or an `update --all` of its environment, would take a CRISPRitz whose index format it
  cannot read; with it, the solver gives such an environment CRISPRitz X.Y only with CRISPRme X.Y.
  The guard was the one safeguard that held in every case the 2.8.1 health check tried, an
  environment already installed included; a repodata patch would cover new installs only.
  CRISPRme 2.8.1's own build 1 (on the channel by 2026-11-11) pins `crispritz >=2.9.1,<2.10`.
  CRISPRitz's release puts the guard in its recipe (its `release-crispritz` skill); CRISPRme's
  checks it is merged before the `crisprme` recipe is (step 5).

2.10.0 is the first release under the policy: CRISPRme goes from 2.8.1 to 2.10.0, skipping
2.9.x, to meet CRISPRitz 2.10.0, which writes index format 2. Before it the two numbered apart
(CRISPRme 2.8.1 ran on CRISPRitz 2.9.1).

## The sync model

There is one source of truth for a version — the number `X.Y.Z` — and it must be
identical in three places: `crisprme.py`, the git tag and the Bioconda recipe. The
`Dockerfile` pins no CRISPRme version, only CRISPRitz; its header comment names the release
and is bumped with the rest. The Bioconda recipe
additionally pins the **sha256 of the GitHub release tarball**, which is why the order of
operations matters: you cannot compute that hash until the GitHub release (and therefore
the tarball) exists.

```
                    ┌──────────────────────────────────────────────┐
                    │             version  X.Y.Z                    │
                    └──────────────────────────────────────────────┘
                                        │
        ┌───────────────────────────────┼───────────────────────────────┐
        ▼                               ▼                               ▼
  crisprme.py                      Dockerfile                       git tag vX.Y.Z
  version = "X.Y.Z"                ARG crispritz_ref=vA.B.C               │
                                                                         ▼
                                                          GitHub release tarball
                                                 .../archive/refs/tags/vX.Y.Z.tar.gz
                                                                         │
                                                             sha256 of that tarball
                                                                         │
                                                                         ▼
                                              Bioconda recipes/crisprme/meta.yaml
                                                {% set version = "X.Y.Z" %}
                                                source.sha256: <hash>
                                                build.number: 0
```

Note the order: the Docker image is built from source on the tag, so it never waits
for Bioconda, while the Bioconda recipe needs the tag's tarball for its sha256. The
typical timeline is:

1. Bump in-repo files → 2. GitHub release/tag (the Docker image publishes from it)
→ 3. Bioconda recipe update (merged).

## The version-sync points

| Location | What to change |
|---|---|
| `crisprme.py` | `version = "X.Y.Z"` (this also sets `__version__`, surfaced by `crisprme.py --version`) |
| `Dockerfile` | `ARG crispritz_ref=vA.B.C` — the CRISPRitz tag the image builds from. There is **no** `ARG crisprme_version`: the image is built from source (`COPY .`), so CRISPRme's own version is pinned only in `crisprme.py`. Its header comment (`# CRISPRme+ X.Y.Z — Python 3.11 image, built FROM SOURCE.`) names the release: bump it by hand, as `prepare_release.py` leaves it. |
| `install_from_source.sh`, `environment.yml` | their header comments (`# Install CRISPRme+ X.Y.Z FROM SOURCE, ...`, `# CRISPRme+ X.Y.Z runtime environment ...`) name the release: bump them by hand with the Dockerfile's (step 2). `install_from_source.sh`'s `CRISPRITZ_REF` default equals the Dockerfile's `crispritz_ref`. |
| Git tag / GitHub release | tag `vX.Y.Z`; notes from the changelog, or short notes that link it where its section is longer than a release body takes (step 4) |
| `recipes/crisprme/meta.yaml` (in `bioconda/bioconda-recipes`) | `{% set version = "X.Y.Z" %}`, `source.sha256`, `build.number: 0`, and the bounded `crispritz >=X.Y.0,<X.(Y+1)` pin: a new minor moves both bounds; within a minor the lower bound moves only to a CRISPRitz patch that fixes something CRISPRme depends on, not with every `crispritz_ref` ([Version policy](#version-policy)) |

The Bioconda `source.url` is templated
(`.../archive/refs/tags/v{{ version }}.tar.gz`) and must not be edited by hand —
bumping `version` repoints it automatically.

## Step-by-step

The commands below are written for bash. In zsh, the default shell of macOS, run
`setopt interactive_comments` first: an interactive zsh reads a `#` as a word, and passes a
command's trailing comment to it as arguments.

### 1. Pre-flight consistency check

Before starting, confirm the repo, the latest tag, and the live recipe all agree
on the *current* (previous) version. If they do not (for example, a recipe update
was missed), fix that first so you start from a consistent state.

```bash
grep -E '^version *= *' crisprme.py
grep -E '^ARG crispritz_ref=' Dockerfile     # the CRISPRitz pin, not CRISPRme's version
grep -E '^# CRISPRme\+ ' Dockerfile          # the release its header comment names
grep -E '^# Install CRISPRme\+ ' install_from_source.sh   # and those of install_from_source.sh
grep -E '^# CRISPRme\+ ' environment.yml     # and environment.yml
git tag --sort=-v:refname | head -1
curl -sL https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/crisprme/meta.yaml \
  | grep -E 'set version|sha256|number:'
```

A release branch may have bumped the version already, before its release: 2.10.0 did, on
`feat/2.10.0`, so that every index rebuilt for it records `crisprme 2.10.0` in the `built_by` of
its `.index_meta.json`. Then `crisprme.py` and the header comments of the `Dockerfile`,
`install_from_source.sh` and `environment.yml` read the new version, X.Y.Z, all four alike, and
the latest tag and the recipe the previous one. That is consistent: step 2's helper reports
`crisprme.py       already at X.Y.Z (no change)`, and its `sed` and the hand edits change nothing.

### 2. Bump the in-repo version pins

Use the helper script, which edits only `crisprme.py` (it looks for an
`ARG crisprme_version` in the `Dockerfile`, finds none in the source-built image, and says
so), is idempotent, and prints the Bioconda-recipe and changelog scaffolds for you. It
leaves the release the `Dockerfile`'s header comment names
(`# CRISPRme+ X.Y.Z — Python 3.11 image, built FROM SOURCE.`), which pins nothing: bump that
by hand.

```bash
python scripts/prepare_release.py X.Y.Z --no-download
sed -i.bak -E 's/^# CRISPRme\+ [0-9]+\.[0-9]+\.[0-9]+ /# CRISPRme+ X.Y.Z /' Dockerfile && rm Dockerfile.bak
git diff crisprme.py Dockerfile     # the version line and the header comment
```

The header comments of `install_from_source.sh` (`# Install CRISPRme+ X.Y.Z FROM SOURCE, ...`)
and `environment.yml` (`# CRISPRme+ X.Y.Z runtime environment ...`) name the release too:
change the version in each by hand, and commit them with the bump (step 4).

(The `--no-download` flag skips the sha256 fetch, which cannot succeed until the
tag exists. You will re-run the script without it in step 5.)

**Three** lines of the CI go before the release commit. Until CRISPRitz's tag exists, a pull
request's image builds take the CRISPRitz commit the release is tested with, each under a comment
`(remove at release)`. The PR build job of `.github/workflows/docker-multiarch.yml` has **two**
`docker/build-push-action` steps that each need the pin -- *Build linux/amd64 and load it (for the
smoke test)* and *Build linux/amd64 + linux/arm64 (validation, no push)* -- and
`.github/workflows/web-e2e.yml` has the third
(`docker build --build-arg crispritz_ref=<commit> -t crisprme:web .`). Pinning only one of the
two multi-arch steps leaves the other fetching a tag that does not exist yet
(`RELEASE_CHECKLIST.md`, Gate A). Once the tag is pushed, delete all three lines and their
comments (web-e2e's step back to `docker build -t crisprme:web .`), so
that every build reads the Dockerfile's `ARG crispritz_ref`, and reword the CHANGELOG's pin entry,
which names the commit, to say the release builds the tag:

```bash
grep -n 'crispritz_ref=' .github/workflows/*.yml    # prints nothing once they are gone
(cd PostProcess && python -m unittest test_ci_workflows)
```

A release changes no file in place that a released package reads from the `main` branch: the
Bioconda package of 2.8.1 runs its self-test on the inputs of `test/data` and against the
brute-force references of `test/benchmark/brute-force-*`, fetched from `main` (the references
checked by their md5). New ones are added beside them:

```bash
git fetch -q origin main && git diff --name-status origin/main...HEAD -- 'test/benchmark/brute-force-*' test/data
# lists added files (A) only
```

### 3. Update the changelog

CRISPRme follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Move the accumulated entries from the `[Unreleased]` section into a new
`## [X.Y.Z] - YYYY-MM-DD` section, grouped under Added / Changed / Deprecated /
Removed / Fixed / Security. Leave a fresh empty `[Unreleased]` at the top and
update the link-reference footer at the bottom of the file.

### 4. Create the GitHub release and tag

Commit the version bump and changelog, push, then create the release. `gh`
creates the tag `vX.Y.Z` as part of the release.

```bash
git add crisprme.py Dockerfile install_from_source.sh environment.yml CHANGELOG.md
git commit -m "Release vX.Y.Z"
git push origin HEAD

gh release create vX.Y.Z \
  --repo pinellolab/crisprme-plus \
  --title "CRISPRme+ vX.Y.Z" \
  --notes-file <changelog-section-for-X.Y.Z>
```

GitHub refuses a release body of more than 125,000 characters, and `gh release create` then
fails. Where the changelog section is longer, write short notes for the release instead: what
changes in results, what is new, how to upgrade, and links to the tag's `CHANGELOG.md` and
`METHODS.md` for the full list. 2.8.1's section was about 322,000 characters, and its release
went out with 5,012 characters of such notes; 2.10.0's section is about 374,000,
and its short notes are [`docs/release-notes-2.10.0.md`](release-notes-2.10.0.md): `gh release
create v2.10.0 ... --notes-file docs/release-notes-2.10.0.md`, its links pointing at the tag. Check
the size first: `wc -c < docs/release-notes-2.10.0.md` under 125,000 (18,715 on 2026-11-18).

A release that publishes indexes (2.10.0's) follows the order of `RELEASE_CHECKLIST.md`, section E:
the local gates, the PI's go, the repo and its card, the publish, `indexes/SHA256SUMS`, the archive
gates and the clean-room from the Hub, the old cards, and only then the tags and the merge, back to
back.

Confirm the tarball is live (HTTP 200) before touching Bioconda:

```bash
curl -sIL https://github.com/pinellolab/crisprme-plus/archive/refs/tags/vX.Y.Z.tar.gz | head -1
```

### 5. Update the Bioconda recipe

Recompute the sha256 from the *published* tarball:

```bash
python scripts/prepare_release.py X.Y.Z        # prints sha256 + the exact meta.yaml diff
# equivalently:
curl -sL https://github.com/pinellolab/crisprme-plus/archive/refs/tags/vX.Y.Z.tar.gz | shasum -a 256
```

There are two ways to get this into `bioconda/bioconda-recipes`:

When the release moves the minor, check first that CRISPRitz's recipe of that minor is merged,
with its guard ([Version policy](#version-policy)), and wait for it if not. The order, for 2.10.0
(`RELEASE_CHECKLIST.md`, Gate C, "The Bioconda order"): before CRISPRitz's GitHub release, the email
to Manuel, who merges the recipes (both recipes, the order, the 72 h windows, the two sha256 once
the tags exist); the `crispritz` recipe of the new minor, with `run_constrained: - crisprme >=X.Y.0`
and the compiled enricher, green on linux-64 and linux-aarch64 and merged within 72 h of its bot's
PR, which merges itself then; then this recipe, its bot PR given the bounded pin
`crispritz >=X.Y.0,<X.(Y+1)` (`>=2.10.0,<2.11`) within 72 h of this release. CRISPRitz's
`docs/RELEASING.md` (step 7, "Cross-repo") gives the pins on its side the same way: this repo's
`ARG crispritz_ref` and `CRISPRITZ_REF` name its tag, the recipe the bounded range.

```bash
curl -sL https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/crispritz/meta.yaml \
  | grep -E 'set version|run_constrained|crisprme'    # version X.Y.z and: - crisprme >=X.Y.0
```

**Autobump (preferred).** Bioconda operates an autobump bot that periodically
watches GitHub releases and opens `Update crisprme to X.Y.Z by BiocondaBot` pull
requests automatically — often within a day of the release. Watch for it:

```bash
gh pr list --repo bioconda/bioconda-recipes --search "crisprme in:title" --state all -L5
```

Verify the auto-PR carries the correct version, sha256, and `build.number: 0`, and
that its `crispritz` pin is the bounded one this release needs (the bot only moves the
version and the hash, so a release that moves the pin, to a new minor or to a lower bound the
version policy raises, corrects it by hand),
wait for CI/lint to go green, and once it is approved, comment
`@BiocondaBot please merge`. A bot PR left as it is gets merged without you: the bot's PR for
crisprme 2.8.1, opened 2026-11-05, was merged by mergify about 72 h later with the earlier
recipe's unbounded pin and without the dependencies 2.8.1's recipe added, which took a build 1 to
correct. Push the recipe's changes to the bot's PR within that time, or ask for it to be held.
To ask the bot to scan immediately rather than wait, comment `@BiocondaBot autobump crisprme` on
a recipe PR/issue.

**Manual PR (when you don't want to wait, or the auto-PR needs correcting).**
Fork `bioconda/bioconda-recipes`, branch from an up-to-date `master`, edit
`recipes/crisprme/meta.yaml` (bump `version`, set the new `sha256`, reset
`build.number` to `0`, and bound the `crispritz` pin as above), and open a PR titled
`Update crisprme to X.Y.Z`. CI builds
and tests the recipe automatically. Handy PR comments: `@BiocondaBot please update`
(sync your branch), `@BiocondaBot please add label` (request review), and
`@BiocondaBot please merge` (after green CI + approval).

> Build-number rule: reset `build.number` to `0` for a **new version**. Only
> **increment** it (keeping the same version) when you rebuild an existing version
> because its dependencies changed.

### 6. Verify everything matches

After the Bioconda PR merges and the package publishes (this can take an hour or
more), confirm that `crisprme.py`, the tag and Bioconda all report `X.Y.Z`, that the
`Dockerfile`'s header comment names it, and that the `Dockerfile` pins the intended CRISPRitz:

```bash
grep -E '^version *= *' crisprme.py
grep -E '^# CRISPRme\+ ' Dockerfile          # the release its header comment names
grep -E '^# Install CRISPRme\+ ' install_from_source.sh   # and those of install_from_source.sh
grep -E '^# CRISPRme\+ ' environment.yml     # and environment.yml
grep -E '^ARG crispritz_ref=' Dockerfile     # the CRISPRitz pin, not CRISPRme's version
git tag --sort=-v:refname | head -1
conda search -c bioconda crisprme | tail -3
conda search -c bioconda crispritz | tail -3    # the X.Y build, with its guard
grep -n 'crispritz_ref=' .github/workflows/*.yml   # prints nothing
```

Optionally rebuild the Docker image to confirm the full chain:

```bash
docker build -t crisprme:X.Y.Z . && docker run --rm crisprme:X.Y.Z crisprme.py --version
```

### 7. Verify the shipped image is functionally complete (scorers + BOTH scores)

A published image must carry the modular scorer env(s) **and actually compute with them** — an
image (or a SIF derived from it) that *imports* TensorFlow but can't score silently degrades every
search to **CFD-only**. The image build already gates this (`scorer_env.build_all` COMPUTE-self-tests
every env in the `SCORER_ENVS` registry and **fails the build** on a broken/miscomputing scorer), but
re-verify the *published* artifact — and the apptainer **SIF** derived from it, since a lean or
mis-converted SIF is exactly how a scorer env goes missing:

```bash
# Docker: every registered scorer env present + COMPUTES (not just imports)
docker run --rm pinellolab/crisprme:vX.Y.Z crisprme.py scorer-env list
docker run --rm pinellolab/crisprme:vX.Y.Z crisprme.py scorer-env check   # runs the compute self-test

# SIF (apptainer): pull from the SAME image and re-check — do NOT ship a SIF that skips this
apptainer pull crisprme_vX.Y.Z.sif docker://pinellolab/crisprme:vX.Y.Z
apptainer run crisprme_vX.Y.Z.sif crisprme.py scorer-env check
```

`scorer-env check` must report `OK` **and** `compute self-test: OK` for every env. As a final
end-to-end gate, run a tiny SpCas9 `complete-search` (a 20-nt guide, a 3-nt 3′ PAM such as NGG)
and confirm that CFD is populated on every row and CRISPR-Bulge on every row with at most one
bulge. Elsewhere `-1` is the designed value: CRISPR-Bulge scores an alignment with at most one
1-bp bulge, so a 2-bulge row reads `-1` (535 of the 633 rows of the `cas9_sg1617` benchmark),
and neither scorer runs for another guide/PAM geometry, so every row of the Cas12a benchmark
reads `-1` for both. A `-1` CRISPR-Bulge score on a 0- or 1-bulge SpCas9 row means the scorer
env is missing or broken in the shipped artifact.

## Rollback / troubleshooting

- **Bad in-repo bump:** `git checkout crisprme.py Dockerfile install_from_source.sh environment.yml CHANGELOG.md`.
- **Premature/incorrect GitHub release:** `gh release delete vX.Y.Z --repo pinellolab/crisprme-plus --cleanup-tag`, then redo.
- **sha256 mismatch in the Bioconda PR:** GitHub occasionally regenerates archive tarballs; recompute the hash from the live tarball and update `meta.yaml`.
- **Version lag between files:** always run the step-1 pre-flight. The `Dockerfile` has pinned no CRISPRme version since the image was first built from source, so the drift to look for is between `crisprme.py`, the tag, the Bioconda recipe and the release the `Dockerfile`'s header comment names (it named 2.4.0 at every tag from v2.5.0 to v2.7.8).
