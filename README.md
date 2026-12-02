# breseqy

breseqy provides a graphical front end to [breseq](https://github.com/barricklab/breseq) and a graphical
output to look more closely at mutational events. It is a Mac app that runs breseq without the command line.

## Citing

For all breseq code please cite:

- Deatherage DE, Barrick JE (2014) Identification of mutations in laboratory-evolved microbes from
  next-generation sequencing data using breseq. *Methods Mol. Biol.* 1151:165–188.

For new-junction (structural variant) predictions:

- Barrick JE *et al.* (2014) *BMC Genomics* 15:1039.

For protein domains: InterPro (Blum M *et al.*, *Nucleic Acids Res.*).

## License

breseqy is free software under the GNU General Public License v3.0 or later. It includes breseq (Barrick
lab), bowtie2, R, Python, Qt and other open-source software, each under its own license.

## Development notes

See [PROJECT_PROMPT.md](PROJECT_PROMPT.md) for the full spec and milestones.

## Status: Milestone 7 — ready to share with the lab

```bash
packaging/make_app.sh        # icon, licenses, app, signature, DMG + zip (about 30 s)
```

- `dist/breseqy-<version>-arm64.dmg`: drag-to-Applications installer with an
  "If breseqy won't open" note (the app is ad-hoc signed, not notarized).
- App icon (`packaging/make_icon.py`), **Help › breseqy User Guide** (bundled
  `breseqy/docs/guide.html`, written for non-programmers), **Help › Licenses**.
- `packaging/collect_licenses.py` copies the license files of all 164 bundled packages
  into the app with `THIRD_PARTY_NOTICES.md`.

## Milestone 6 — batches and comparisons

- **Queue tab:** *Add batch of samples…* picks read files or a whole folder and groups them
  into samples automatically (R1/R2 mates, multiple lanes), using the reference and
  options from the New run tab. Samples run one after another, each followed by its
  breseqy report. Start, pause after the current sample, cancel, reorder, remove, run
  again. The queue is saved (`~/Library/breseqy/queue.json`) and resumes after quitting.
- **Compare:** when a batch finishes it is compared automatically (or use the Compare tab,
  or *Compare selected…*). `comparison.html` shows genes changed in more than one sample
  (parallel hits, even when the exact changes differ), a sample × change matrix with read
  frequencies linking to each sample's cards, filters (hide changes in every sample,
  hide group 4), `comparison.tsv`, and breseq's own `gdtools COMPARE` table with proper
  sample names.
- CLI: `python -m breseqy.report.compare OUT RUN1 RUN2 … [--names a,b] [-r ref.gbk]`,
  or `breseqy.app/Contents/MacOS/breseqy --compare …`.

## Milestone 5 — protein domains

Protein cartoons now show a **domain track**: Pfam/SMART/CDD domains and repeats,
signal peptides, transmembrane helices, coiled coils, disordered regions, plus
annotations from your own GenBank file (e.g. `misc_feature` notes such as
"signal peptide" or "6-heme cytochrome", tied to genes by `locus_tag`, which take
priority). Sentences say which domains a change hits, keeps or removes.

- **Opt-in** (Preferences, ⌘, — asked once at the first report): looks up precomputed
  InterPro results by the protein's **MD5 checksum only** (InterPro Matches API,
  `POST https://www.ebi.ac.uk/interpro/matches/api/matches`, ~1 s for 100 proteins).
- **Optional email:** proteins not yet in InterPro are sent to InterProScan
  (EBI requires an email; sequences are sent; 1–5 min each, up to the wait you set).
- Results are cached in `~/Library/breseqy/interpro_cache/` (one file per protein).
- CLI: `python -m breseqy.report RUN --interpro [--email you@lab.edu]`.

## Milestone 4 — a Mac app you can share

```bash
packaging/make_app.sh          # builds, signs (ad-hoc) and zips the app
```

- Output: `dist/breseqy-<version>-arm64.zip` (~176 MB) containing `breseqy.app`
  (Apple Silicon). The app itself is built in `~/Library/Caches/breseqy-build/`
  because iCloud Drive (Documents sync) adds Finder metadata that breaks code signing.
- Everything is inside: Python, Qt, and a trimmed breseq 0.40.1 + bowtie2 + R
  engine (1.1 GB conda env → 294 MB, shipped as a 112 MB archive).
- On first launch the engine is unpacked once to `~/Library/breseqy/engines/<id>/`
  (about 10 s, shown in the window). conda environments contain absolute paths,
  so they must live at one fixed place; this also lets users move the app freely.
- **Help › Test breseqy Installation** (or `breseqy.app/Contents/MacOS/breseqy --selftest`)
  makes a small genome with two planted mutations, runs breseq and builds a report.
- Command line inside the app: `--selftest [DIR]`, `--report RUN_DIR [-r ref.gbk]`,
  `--setup-engine`.

**Giving it to lab members:** send the zip. After unzipping, the first launch is blocked
because the app isn't notarized: right-click › Open, or on newer macOS go to System
Settings › Privacy & Security and click **Open Anyway**. (Notarization needs an Apple
Developer account; see milestone 7.)

## Milestone 3 features


**Graphical mutation report.** After every run (or File › Make Report for an Existing
breseq Folder…, or `python -m breseqy.report RUN_DIR [-r ref.gbk]`), breseqy writes
`RUN_DIR/breseqy_report/`:

- `report.html`: one self-contained page with a genome overview, a filterable and sortable
  table, and one card per mutation with a gene-neighbourhood cartoon, a protein cartoon
  and a plain-English sentence, linking back to breseq's evidence pages.
- `figures_protein.html`, `figures_intergenic.html`, `figures_junctions.html`, `figures_other.html`:
  shorter pages with each change described on the left and a clickable thumbnail of its figure
  on the right. A row of links to them is added under the navigation bar of breseq's
  `output/index.html` (between `<!--breseqy-link-->` markers, replaced on every rebuild).
- Mutations are listed in four groups: (1) changes a protein (stop-creating first, then
  amino-acid changes), (2) likely promoter region, (3) silent and other intergenic changes,
  (4) possible sequencing errors (homopolymer/repeat runs).
- In polymorphism mode a slider hides mutations below a read frequency (starts at 30%).
- **Inserted DNA** (IS elements/transposons from breseq MOB calls or paired junctions, and
  insertions >50 bp): a second diagram shows the genes *inside* the inserted DNA in their new
  orientation, predicted outward promoters and terminators, and what that may do to nearby genes:
  read-through that could increase expression, polar effects on co-transcribed genes, antisense
  transcription, whether the 3′ part of an interrupted gene can still be expressed, and
  in-frame re-initiation with a Shine–Dalgarno site. Insertions predicted to increase a gene's
  expression are listed in group 2 if they don't disrupt a gene.
- "Other evidence" cards: unassigned junctions grouped into IS insertions and deletions,
  and missing-coverage regions.
- `figures/*.png|svg`, `breseqy_figures.pdf` (one figure per page), and `mutations.tsv`.

Uses breseq's `data/reference.gff3` when present, or the GenBank file you choose (sequence
names are matched by length if they differ).

## Milestone 2 features


- **Files:** drag in reference(s) and reads; sample name and output folder are
  suggested automatically.
- **Options** come from [`breseqy/options_schema.yaml`](breseqy/options_schema.yaml):
  every breseq 0.40.1 option, with plain-English labels and tooltips. Basic
  options sit on the main form; the rest are under **Advanced options**, in tabs
  (a dot marks tabs with changes). Empty field = breseq's default, and defaults
  that depend on polymorphism mode update when you tick it.
- **Command preview** shows the exact breseq command that will run.
- **Checks before running:** reference format (GenBank/GFF3/FASTA, protein
  records, missing genes, gzip), read format (FASTQ/SAM/BAM, long reads →
  nanopore hint), missing R1/R2 mates, writable output folder, and free disk space.
- **Settings:** File › Save Settings / Open Settings (also opens any
  `breseqy_run.json` from a previous run). Options from your last run are
  restored at launch (files and read limit are not).
- Live log, stage progress (15 steps), Cancel, and optionally opening results
  when finished.

## Developer setup (Apple Silicon)

```bash
# 1. engine: breseq 0.40.1 + bowtie2 + R  (~1 GB, into ./.engine)
packaging/build_engine.sh

# 2. app environment
CONDA_OVERRIDE_OSX=15.0 conda create -y -n breseqy-dev -c conda-forge --override-channels \
  python=3.12 pyside6 pytest pyyaml biopython matplotlib jinja2 pyinstaller conda-pack
conda run -n breseqy-dev pip install -e . --no-deps

# 3. run
./run_dev.sh
```

Tests: `conda run -n breseqy-dev pytest`
Headless end-to-end check:
`python scripts/smoke_run.py OUTDIR ref.gbk R1.fastq.gz R2.fastq.gz -l 10`
(add `--cancel-after 2` to test cancelling).
GUI end-to-end check (offscreen): `python scripts/gui_run_check.py OUTDIR`.

## License

breseqy is free software under the **GNU General Public License v3.0 or later** (see `LICENSE`).
The app bundles breseq (Barrick lab; GPL), bowtie2 (GPL-3.0-or-later), R (GPL), Python,
Qt/PySide6 (LGPL-3.0) and other open-source packages, each under its own license; breseq,
bowtie2 and R run as separate programs. See Help › Licenses in the app.

If you use breseq results, please cite: Deatherage & Barrick (2014) *Methods Mol. Biol.*
1151:165–188 (and Barrick et al. 2014 *BMC Genomics* 15:1039 for junction predictions).
