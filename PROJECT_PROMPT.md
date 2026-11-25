# breseqy — project prompt / build spec

Use this document as the brief for building breseqy. Work milestone by milestone; each milestone ends with something launchable on the developer's Mac.

## Purpose

breseqy is a Mac desktop app that does two things:

1. **Runs breseq without the command line.** The user picks reference files, read files and an output folder, sets options in plain-language forms, and clicks Run. The app ships with everything it needs (breseq, bowtie2, R), so nothing has to be installed.
2. **Draws a graphical mutation report.** For every SNP, insertion, deletion, mobile-element insertion, amplification, missing-coverage region and new junction, the report shows where the change sits in the gene and the protein. Gene cartoons include the neighboring genes, and protein cartoons show domains, signal peptides and TM helices.

## Decisions already made

| Topic | Decision |
|---|---|
| GUI stack | Python 3.12 + **PySide6** (Qt 6), packaged as a `.app` with **PyInstaller** |
| First target | macOS **arm64** (Apple Silicon), unsigned; lab members right-click → Open the first time. Intel/universal, signing and notarization come later. |
| Dependencies | **Bundled inside the .app**. A build script creates a micromamba env (`breseq` 0.40.x and `bowtie2` 2.5.x from bioconda/osx-arm64, plus `r-base`), runs `conda-pack` on it, and places it at `breseqy.app/Contents/Resources/engine/`. The app runs only the bundled binaries and never relies on the user's PATH. |
| Report format | **Both**: one self-contained interactive HTML report (inline SVG + vanilla JS, with no CDN so it works offline) and static PNG/SVG/PDF figures (matplotlib) for slides and papers |
| Protein features | **InterPro / InterProScan 5 REST API** at EBI (Pfam, SignalP, Phobius/TMHMM in one job). Results are cached by protein-sequence SHA-1. EBI requires a contact email: ask for it in Preferences and never fill it in automatically. Without internet, fall back to GenBank `sig_peptide`/`transmembrane`/`region` features if present. |
| Run types (v1) | Single sample; batch queue (many samples, one reference set); multi-sample comparison via `gdtools COMPARE`; **re-draw an existing breseq output folder** without re-running |
| Location | `~/Projects/GitHub/breseqy` (git repo; outside iCloud-synced Documents) |

## Facts about breseq to build on

- breseq is C++ with R and is GPL-2.0. The latest release is v0.40.3; bioconda osx-arm64 currently has 0.40.1. The developer's existing conda env is 0.38.1 x86_64 (Rosetta). Don't use it for the bundle.
- Command: `breseq -r ref1.gbk [-r ref2.gbk …] [options] reads1.fastq[.gz] reads2.fastq[.gz] …`
- The reference can be GenBank (preferred, because it carries annotations), GFF3 or FASTA.
- The full option list comes from `breseq -h`. The app should generate its option forms from a hand-curated schema in `breseqy/options_schema.yaml` (name, flag, type, default, group, plain-English help, basic/advanced).
  - **Basic:** `-r`, reads, `-o`, `-n`, `-j` (default = CPU cores − 1), `-p` polymorphism mode ("my sample is a mixed population"), `-x` nanopore, `-l` limit fold coverage, `-c` contig reference (plasmids), `-t` targeted sequencing.
  - **Advanced (collapsed):** read file options, alignment options (`-m`, `-b`, `--require-match-fraction` …), junction options, consensus RA thresholds, polymorphism RA thresholds, bowtie2 strings, `--no-junction-prediction`, `--brief-html-output`, `--no-javascript`.
- Output layout:
  - `output/`: `index.html`, `marginal.html`, `summary.html`, `log.txt`, `evidence/`, `evidence/annotated.gd`
  - `data/`: `output.gd`, `annotated.gd`, `reference.bam/.bai`, `reference.fasta/.fai`, `reference.gff3`, `summary.json`, `*.unmatched.fastq`
- GenomeDiff (`.gd`) is tab-delimited: `type id parent_ids <positional fields> key=value…`
  - Mutations: SNP, SUB, DEL, INS, MOB, AMP, CON, INT, INV.
  - Evidence: RA, MC (missing coverage), JC (new junction), UN.
  - Annotation keys seen in real `annotated.gd` files: `gene_name`, `gene_position` (e.g. `coding (10-1218/1230 nt)`), `gene_product`, `gene_strand`, `locus_tag`, `genes_inactivated`, `locus_tags_inactivated`, `mutation_category`, `position_start`, `position_end`, `ref_seq`, plus SNP keys such as `aa_position`, `aa_ref_seq`, `aa_new_seq`, `codon_position`, `snp_type`, and `frequency`. Verify the keys against real files instead of assuming them.
- `gdtools ANNOTATE`/`COMPARE` (`-r ref … -f HTML|GD|TSV|JSON`) builds the cross-sample table.

## Existing code to reuse

`~/Projects/viewvariants/breseq_junction_view.py` (≈1300 lines) and `breseq_junction_summary.py` already:

- parse `evidence/annotated.gd`
- pair JCs into mobile-element/IS insertions (two JCs sharing a target site, with the other sides at the ends of a repeat)
- rebuild gene coordinates from `gene_position` strings and draw matplotlib cartoons

Port this logic into `breseqy/report/` as a tested library instead of copying it wholesale.

Test data on this machine:

- `~/Projects/Emily_mutants/*/` (runs with DEL, JC, MC and RA)
- `~/Projects/viewvariants/ESZ_P3`, `ESZ_I1` (MOB/junction-heavy)
- reference `~/Projects/viewvariants/GSU_DSMZ_signal_beta_multiheme.gbk`

## Architecture

```
breseqy/
  app/                  PySide6 GUI
    main_window.py      tabs: New Run · Queue · Compare · Open Results · Preferences
    run_form.py         drag-and-drop file pickers, options generated from schema
    log_view.py         live log, stage progress bar, Cancel
  engine/
    locate.py           finds bundled engine (frozen .app) or a dev env (BRESEQY_ENGINE env var)
    runner.py           QProcess wrapper: builds the argv list (never a shell string), sets PATH to engine/bin, streams stdout and stderr, parses breseq stage lines into progress, writes run.json next to the output
    queue.py            batch queue persisted to ~/Library/Application Support/breseqy/
    gdtools.py          COMPARE/ANNOTATE wrappers
  report/
    gd_parser.py        GenomeDiff → dataclasses (mutations linked to evidence)
    reference.py        Biopython GenBank loader: genes, CDS, translations, neighbors
    events.py           classify each mutation/evidence into a drawable event (incl. MOB/JC pairing)
    protein.py          maps a change to aa coordinates; frameshift/truncation/in-frame effects
    interpro.py         EBI REST client, polling, cache, offline fallback
    draw_static.py      matplotlib figures (PNG/SVG/PDF)
    draw_html.py        Jinja2 → single self-contained breseqy_report.html
  options_schema.yaml
packaging/
  build_engine.sh       micromamba create → conda-pack → engine/ (records versions)
  breseqy.spec          PyInstaller spec, bundles engine/ into Resources, icon, Info.plist
  make_app.sh           one command: build engine (cached) + PyInstaller → dist/breseqy.app
tests/                  pytest, with small .gd/.gbk fixtures cut from the test data
```

## Report contents

For each mutation, one card with:

- **Genome strip:** the mutation's position on the replicon (chromosome/plasmid), to scale.
- **Gene neighborhood:** about ±3 kb of gene arrows (strand, names, locus tags), with the change marked:
  - SNP/small indel: a tick
  - DEL/MC: a shaded span, with partial genes clipped
  - INS: a wedge
  - MOB: the inserted element drawn above with its orientation and target-site duplication
  - AMP: repeated copies
  - JC: both sides with a connecting arc
- **Protein view** (if in a CDS): a bar from the N- to C-terminus with InterPro domains, signal peptide and TM helices, and the affected residue or range marked. For SNPs, show the codon change and aa change (e.g. `G123D`, `ggc→gac`). For frameshifts and nonsense changes, show the truncated product and how much of each domain is lost. For intergenic changes, show the distance to the nearest start codons (possible promoter effects).
- **Plain-English sentence**, e.g. "1,209-bp deletion removes 98% of MMJJ_RS08750 (group 1 glycosyl transferase), including its glycosyltransferase domain."
- A link to breseq's own evidence page for that item.

The HTML report also includes: a sortable summary table, a filter by mutation type, a whole-genome overview, and, for comparisons, a sample × mutation matrix.

## Milestones (each one is launchable)

1. **Skeleton + dev engine:** a repo scaffold, a dev micromamba env, and a PySide6 window that runs breseq on a test dataset with a live log and Cancel. Run with `python -m breseqy`.
2. **Full run form:** schema-driven Basic/Advanced options, validation (does the file exist, is the reference GenBank, are reads paired), a saved run config, and opening `index.html` when the run finishes.
3. **Report v1 (offline):** gd_parser, reference, events and static figures for every mutation type, and a single-file HTML report. "Open Results" re-draws existing folders. Checked against Emily_mutants and ESZ_P3.
4. **Packaging:** `make_app.sh` builds `dist/breseqy.app` with the bundled engine. It works on a Mac with no conda (test as a fresh user account or with PATH stripped).
5. **Protein features:** InterPro client, cache, Preferences email field, domain overlays and the offline fallback.
6. **Batch + Compare:** a persistent queue, then gdtools COMPARE with the cross-sample matrix and figure.
7. **Polish:** app icon, a DMG, an in-app breseq version and citation notice (required: breseq is GPL and asks to be cited), and a user guide.

## Constraints

- The app is for non-technical users. Error messages must say what to do ("This file doesn't look like a GenBank file. Export it from NCBI as 'GenBank (full)'"), never just pass on a traceback.
- Never block the UI thread. Runs happen in QProcess, and report building happens in a worker thread.
- Paths can contain spaces (the real test data does). Always pass argv lists, never shell strings.
- Keep GPL compliance: bundling breseq means breseqy is distributed under GPL-compatible terms, and the repo includes breseq's license and source link.
- Pin versions in `packaging/engine-lock.txt` so builds are reproducible.
