# breseqy

A friendly Mac app for running [breseq](https://github.com/barricklab/breseq)
without the command line, plus (coming soon) a graphical report that shows where
each mutation falls in its gene and protein.

See [PROJECT_PROMPT.md](PROJECT_PROMPT.md) for the full spec and milestones.

## Status: Milestone 1

- PySide6 window: drag in reference + reads, choose an output folder, set
  processors / polymorphism mode / nanopore / read limit, **Run**, live log,
  stage progress, **Cancel** (stops breseq and its bowtie2/R children),
  **Open results**.
- Uses its own breseq engine in `.engine/` (never the user's PATH).
- Each run writes `breseqy_run.json` (settings, versions, status) and
  `breseqy_run.log` (full console output) into the output folder.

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

## License

breseqy bundles breseq (GPL-2.0-or-later) and is distributed under GPL-2.0-or-later.
If you use breseq results, please cite: Deatherage & Barrick (2014)
*Methods Mol. Biol.* 1151:165–188.
