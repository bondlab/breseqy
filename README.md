# breseqy

A friendly Mac app for running [breseq](https://github.com/barricklab/breseq)
without the command line, plus (coming soon) a graphical report that shows where
each mutation falls in its gene and protein.

See [PROJECT_PROMPT.md](PROJECT_PROMPT.md) for the full spec and milestones.

## Status: Milestone 2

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

breseqy bundles breseq (GPL-2.0-or-later) and is distributed under GPL-2.0-or-later.
If you use breseq results, please cite: Deatherage & Barrick (2014)
*Methods Mol. Biol.* 1151:165–188.
