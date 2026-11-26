# breseqy: future work, written as ready-to-use prompts

Written 2026-11-25 after a review of breseqy 0.4.0 (about 9,700 lines; 51 tests).
Each prompt below is self-contained: paste the **shared context** first, then one prompt, into a new
Claude Code session opened in `~/Projects/GitHub/breseqy`. Prompts are grouped by theme and
tagged with a priority (P1 = do first) and a rough size (S < 1 h, M = a few hours, L = a day or more).

---

## Shared context (paste this before any prompt)

> breseqy is a PySide6 Mac app (GPL-3.0-or-later) in `~/Projects/GitHub/breseqy` that runs breseq 0.40.1
> (bundled engine with bowtie2 and R, unpacked to `~/Library/breseqy/engines/<id>`) and builds an HTML report
> with gene/protein cartoons. Key modules: `breseqy/engine/` (runner, inputs/preflight, genbank_check, queue,
> locate, schema), `breseqy/report/` (gd parser, reference loader, effects, draw, insertion, interpro, proteins,
> qc, unmapped, compare, report), `breseqy/app/` (main_window, queue_tab, compare_tab, preferences, widgets).
> Dev Python: `/Users/daniel/miniforge3/envs/breseqy-dev/bin/python`; tests: `python -m pytest -q`.
> Rules: test GUI code with `BRESEQY_SETTINGS=breseqy-test` (never the user's real preferences); never send
> email addresses or sequences to web services unless the user opted in (InterPro sends only MD5 checksums
> by default); never modify a user's original files (write `NAME_breseqy.ext` copies); test on copies of run
> folders in the scratchpad, not the originals in `~/Projects/breseq_testing`; commit only when asked.
> Test data: `~/Projects/breseq_testing/` (ES_P1 and ESZ_I1 reads + finished runs, reference
> `~/Desktop/DSMZ/GSU_DSMZ_signal_beta_multiheme.gbk`), `~/Projects/Emily_mutants/old breseq/EHH_25`.
> Packaging: `packaging/make_app.sh` builds `dist/breseqy-X.Y.Z-arm64.dmg`; bump `breseqy/__init__.py` and
> `pyproject.toml`. Add every new check or fix to section 11 of `breseqy/docs/guide.html`.

---

## A. Correctness problems found in the review

### A1. Use each gene's genetic code (P1, S)
> `breseqy/report/reference.py` parses `/transl_table` into `Feature.transl_table`, but `translate()` always uses the
> standard code (table 11). For organisms with table 4 (Mycoplasma, Spiroplasma: TGA = Trp) breseqy would call
> false nonsense mutations and wrong protein lengths. Make `translate()` take a table number and use
> `Bio.Data.CodonTable` (Biopython is already a dependency); pass `f.transl_table` everywhere a CDS is translated
> (`Reference.protein`, `effects._protein_change`, `insertion.py` ORF/read-through code). Keep alternative start
> codons translated as M. Done when: a test with a table-4 gene containing TGA gives a full-length protein and a
> missense (not nonsense) call; all existing tests pass.

### A2. Combine mutations that hit the same gene (P1, M)
> `effects.build_mutation_event` applies each mutation to the reference on its own. Two SNPs in one codon, or a
> frameshift followed by a compensating indel, are then described wrongly. For consensus mutations
> (frequency 100%), group mutations by the CDS they fall in, apply them together (reuse `_apply`, extended to a
> list of edits in genome order), and when the combined protein differs from the individual results, add a
> combined effect to each event ("together with SNP_7 this gives …") and a gene-level row on the report. In
> polymorphism mode, only combine mutations at the same frequency (±5%), and say it's an assumption. Done when:
> tests cover two SNPs in one codon and a +1/−1 compensating pair; the report shows the combined result.

### A3. Report stays fast with thousands of events (P2, M)
> `report.build_report` draws an SVG, PNG and PDF page for every event. Polymorphism-mode runs can have thousands
> of mutations; low-coverage runs thousands of missing-coverage regions (already capped at 30 when coverage is
> low). Draw figures only for events at or above the frequency cutoff plus all tier-1/2 events, cap PNG/PDF
> export (e.g. 300 figures), and list the rest in the table with a "draw this" note. Show a progress estimate.
> Done when: a synthetic GenomeDiff with 5,000 polymorphisms builds in under a minute and the HTML stays
> under ~30 MB.

### A4. Interpret more kinds of new junctions (P2, M)
> `effects.interpret_junctions` recognises IS-like junction pairs and deletions. Add: inversions (two junctions
> with flipped strands bounding a segment), tandem duplications (junction joining a segment's end back to its
> start; cross-check coverage ~2×), junctions between replicons (chromosome ↔ plasmid: integration or
> co-integrate), and junctions to sequences supplied as junction-only references (e.g. the non-reference
> contigs from `unmapped_reads/`) reported as "insertion of contig X at …". Use breseq's own JC fields
> (side_*_seq_id/position/strand, coverage) and keep all of these labelled as inferred. Done when: synthetic GD
> tests for each pattern pass and the ESZ/EHH reports don't change for existing events.

---

## B. Error handling and ease of use

### B1. Explain breseq failures in plain English (P1, M)
> When breseq exits with an error, the user sees only the raw log. Create `breseqy/engine/errors.py` with a
> table of regular expressions → (cause, what to do), matched against the last ~200 log lines
> (`breseqy_run.log`). Start with: reads/reference mismatch, "No reads aligned", out of memory / killed,
> disk full (No space left on device), R plotting failure, bad GenBank/FASTA parse errors, bowtie2 index failure,
> quality-score format errors, permission denied, missing input file. Show the explanation in the failure dialog,
> the log, and the queue status. Done when: unit tests feed captured log snippets for each pattern; an unknown
> error still shows the last lines plus "Help › Save Diagnostics".

### B2. "Is this the right reference?" check before a long run (P1, S)
> Reuse the k-mer code in `breseqy/report/unmapped.py` (`_kmer_counts`, `reference_kmers`): before starting
> breseq, sample ~20,000 reads, count what fraction of their 31-mers occur in the reference, and warn if it's
> under ~60% ("these reads may not be from this strain, or a plasmid is missing"). It should take a few seconds
> and run in the existing pre-run thread chain in `main_window._start` (after the read check). Done when: ES_P1
> reads vs the GSU reference pass, and the same reads vs the EHH_25 reference are flagged.

### B3. Watch disk space during runs (P2, S)
> `inputs.preflight` checks free space once. In `BreseqRun`, check free space at each stage change and every few
> minutes; below a margin (e.g. 5 GB or 1× read size), pause the queue, warn, and suggest freeing space;
> below 1 GB cancel cleanly so the run can resume. Done when: a test with a mocked `shutil.disk_usage` triggers
> the warning and the cancel.

### B4. Time remaining, notifications, recent reports (P2, M)
> (a) Record stage timings of finished runs in `~/Library/breseqy/history.json` (reads, genome size, threads,
> seconds per stage) and show "about N minutes left" from similar past runs. (b) Post a macOS notification when a
> run or queue finishes or fails (Qt `QSystemTrayIcon.showMessage`, or `osascript -e 'display notification'`).
> (c) Add File › Open Recent Report (last 10 reports). Done when: each is covered by a small test or an offscreen
> GUI check, and notifications can be turned off in Preferences.

### B5. Help › Save Diagnostics (P1, S)
> Add a menu item that zips, for the current or chosen run: breseqy version and engine versions,
> `breseqy_run.json`, `breseqy_run.log`, `output/summary.json`, `output/output.gd`, the report notes, preferences
> with the email address removed, and macOS version. Never include reads or the reference sequence. Save it to
> the Desktop and reveal it in Finder. Done when: a test checks the zip's contents and that no email or FASTQ is
> inside.

### B6. Polymorphism-mode quality checks (P2, M)
> `report/qc.py` checks mapping and coverage only. For polymorphism runs, add: a frequency histogram in the report,
> a warning when many polymorphisms have strong strand bias or sit in homopolymers (breseq RA fields), and a
> warning when coverage is too low for the requested minimum frequency (e.g. 5% at 60× is ~3 reads). Done when:
> the checks run on a polymorphism test run and appear at the top of the report.

### B7. Compare: subtract the ancestor and test for parallel evolution (P2, M)
> In the Compare tab (`app/compare_tab.py`, `report/compare.py`), let the user mark one sample as the ancestor and
> remove its mutations from the others (`gdtools SUBTRACT`, already in the engine). Add a gene-level table of genes
> hit independently in two or more lineages, with a simple significance estimate (hits vs expectation from gene
> length and total mutations, Poisson), as parallel hits point to selection. Done when: tested on the
> ES_P1/ESZ_I1 pair with one marked as ancestor.

### B8. Reproducibility footer (P2, S)
> Every report should record: breseqy and engine versions, the exact breseq command, the reference file name and
> SHA-256, whether it was a `_breseqy` fixed copy, InterPro settings, and the date. Put it in the report footer and
> a `breseqy_report/provenance.json`. Done when: present in a rebuilt ESZ_I1 report.

### B9. Distribution: Intel/universal build, notarization, update check (P3, L)
> (a) Build an osx-64 engine (bioconda `breseq` for osx-64) and a universal or second Intel DMG. (b) Sign with a
> Developer ID and notarize (`xcrun notarytool`) so users don't need right-click › Open (needs an Apple Developer
> account; ask before doing anything that costs money). (c) Optional update check against a lab shared folder or
> GitHub releases, opt-in, sending nothing personal. Done when: the Intel DMG passes the self-test on an Intel
> Mac or under Rosetta.

### B10. Continuous testing and code health (P2, M)
> Add a GitHub Actions workflow (macos-14) that installs the dev environment and runs `pytest`, plus a report
> snapshot test (build a report from a small committed fixture run and compare key HTML text). Split
> `app/main_window.py` (~1,100 lines) into run-setup, checks (references, reads, domains, drives) and report
> controllers without changing behaviour. Done when: CI is green and the GUI checks in `scripts/` still pass.

### B11. One-click follow-ups from the unmapped-reads finding (P2, S)
> When `unmapped_reads/nonreference_contigs.fasta` exists, add buttons to the report and a menu action:
> "Re-run with these contigs as junction-only references" (fills the New run tab, opens Advanced › Reference) and
> "Map the unmatched reads to a plasmid…" (New run with `unmapped_reads/*.fastq.gz` as reads and a chosen
> plasmid as reference). Done when: both pre-fill the form correctly in an offscreen GUI test.

---

## C. More information about genes and regions

### C1. Gene information from UniProt, KEGG and STRING (P1, M)
> For each gene hit by a mutation, look up (opt-in, cached in `~/Library/breseqy/annotation_cache/`, same consent
> pattern as InterPro in `app/preferences.py`) these endpoints, all verified to work for G. sulfurreducens
> (taxon 243231) by locus tag:
> - UniProt: `https://rest.uniprot.org/uniprotkb/search?query=gene:GSU0618+AND+organism_id:243231&fields=accession,protein_name,gene_names,cc_function,cc_subcellular_location,go_p,go_f,ec,xref_alphafolddb,xref_string,xref_kegg&format=tsv`
>   (GSU0618 → Q74FJ0, omcE)
> - KEGG: `https://rest.kegg.jp/get/gsu:GSU0618` (pathways, KO orthology, Pfam motifs; free for academic use)
> - STRING: `https://string-db.org/api/tsv/interaction_partners?identifiers=243231.GSU0618&species=243231&limit=5&caller_identity=breseqy`
> The organism's taxon and KEGG code come from the GenBank `source` /db_xref="taxon:…" (ask once if missing).
> Show function, location, pathways and top partners on each card with links out, and add a "pathways hit"
> summary to the report. Only public identifiers are sent. Done when: the ESZ_I1 report shows omcE's UniProt
> function, KEGG pathways and STRING partners, and works offline from the cache.

### C2. Where a mutation sits in the predicted structure (P2, M)
> For missense and in-frame changes, fetch the AlphaFold model for the UniProt accession
> (`https://alphafold.ebi.ac.uk/api/prediction/Q74FJ0` gives `cifUrl`, `plddtDocUrl`, `paeImageUrl`; Q74FJ0 has
> average pLDDT 85), read the per-residue confidence (pLDDT) at the mutated residue, and say "in a confidently
> folded region (pLDDT 92)" or "in a disordered region (pLDDT 35)". Add a link that opens the structure in the
> AlphaFold/Mol* viewer at that residue. Check the UniProt sequence matches the reference protein before
> using positions (warn if not). Done when: tested on omcE and a cached fixture.

### C3. Is the changed amino acid conserved? (P2, M)
> For missense mutations inside a Pfam domain (already known from InterPro), download that domain's profile HMM
> from InterPro (`https://www.ebi.ac.uk/interpro/api/entry/pfam/PF09699?annotation=hmm`; verified: returns a
> gzip-compressed HMMER3 profile, here Paired_CXXCH_1), align the protein with `pyhmmer` (MIT license,
> pip-installable, bundles HMMER; not yet in the dev environment, so add it to `pyproject.toml` and check
> PyInstaller bundles it), and report how conserved the residue's match state is
> plus the BLOSUM62 score of the change ("Gly→Glu at a highly conserved position of the Paired CXXCH domain").
> Cache HMMs. Done when: unit tests with one small HMM fixture pass and missense cards show the result.

### C4. Heme-binding (CXXCH) motifs and lab-specific HMMs (P1, S–M)
> breseqy already shows GenBank notes like "4 heme-binding sites". Add a built-in scan of every affected protein
> for c-type heme motifs (CXXCH, plus CXXXCH and CXXXXCH, and the CXXCK variant) and say when a mutation removes
> or changes one ("loses heme site 3 of 4"), counting hemes kept after truncations. Also let Preferences point
> to a folder of the lab's own HMMs (e.g. `~/Lab/Bioinformatics/ImcH_hmm`, FeGenie HMMs) and search affected
> proteins with `pyhmmer`, showing hits as protein features. Done when: omcE (4 heme sites) and a truncating
> mutation report the right counts.

### C5. Promoters, operons and transcription start sites from data (P1, M)
> `effects._flanking` calls anything within 400 bp upstream of a gene a "possible promoter" and ignores operons.
> Let users load transcription data: Rockhopper output (the lab has Rockhopper and RNA-seq), a GFF/BED of
> transcription start sites, or an operon table. Then (a) classify intergenic mutations by distance to the real
> TSS (−35/−10 region, 5′ UTR, ribosome-binding site), (b) mark genes inside an operon so a mutation upstream of
> gene 2 isn't called its promoter, and (c) predict polar effects of truncations/insertions on downstream operon
> genes for all mutation types (reuse `insertion.py` logic). Fall back to the current rule without data. Done when:
> a small TSS/operon fixture changes the classification as expected.

### C6. Better regulatory-site and RNA-element prediction (P3, M)
> Improve `insertion.find_promoters` (simple σ70 consensus count) with position weight matrices for σ70 and the
> alternative sigma factors σ54 and σ28, and optionally transcription-factor motifs for the organism from
> PRODORIC or RegPrecise. Check whether an intergenic mutation creates or breaks a predicted site (score before vs
> after). Search affected intergenic regions for riboswitches and small RNAs with Rfam covariance models
> (Infernal, available on bioconda). Done when: before/after scores appear on intergenic cards.

### C7. Ribosome-binding site and mRNA folding effects (P3, M)
> For mutations in the 5′ UTR or the first ~30 codons, report the change in Shine–Dalgarno strength (reuse
> `insertion.sd_score`) and in folding energy around the start codon (ViennaRNA's Python bindings, bioconda), and
> for synonymous changes the codon's usage in the genome's highly expressed genes. Done when: a test sequence
> gives the expected before/after values.

### C8. Identify non-reference DNA automatically (P2, M)
> For `unmapped_reads/nonreference_contigs.fasta`: (a) opt-in NCBI BLAST through the URL API
> (`https://blast.ncbi.nlm.nih.gov/Blast.cgi`, CMD=Put / CMD=Get, megablast vs core_nt; this sends the contig
> sequences, so ask first and follow NCBI's rate limits), showing the top hits in the report; (b) optional local
> labelling with AMRFinderPlus (resistance genes), ISEScan (IS elements) and MOB-suite (plasmids) from
> bioconda, added to the engine as an optional download. Done when: the ESZ_I1 2.4 kb element gets a BLAST
> description in its report (with consent).

### C9. Literature and lab history (P3, S)
> Add Europe PMC search links per gene (locus tag + gene name + organism), and keep a local index of every report
> built on this Mac (`~/Library/breseqy/history.json`: sample, gene, mutation) so cards can say "omcE is also
> mutated in 3 other samples you've analysed (list)". Done when: the index updates after each report.

---

## D. A GenBank file that perfectly matches the breseq results

### D1. "Make Updated Reference" (P1, L)
> Goal: from a finished run, build `NAME_updated.gbk` (plus FASTA/GFF3) whose sequence is the sequenced strain,
> so re-running breseq on the same reads against it finds no mutations. Add `breseqy/engine/apply.py`, a
> File › Make Updated Reference… action and a CLI (`python -m breseqy --apply RUN`). Steps:
> 1. Start from the reference actually used (from `breseqy_run.json`; prefer the `_breseqy` fixed copy).
> 2. Apply breseq's mutation calls with the bundled `gdtools APPLY -f GENBANK -r REF -o OUT.gbk -a applied.gd
>    output/output.gd`. Tested on ESZ_I1: it applies the 7 consensus mutations in 0.5 s (3,812,553 → 3,809,838 bp),
>    trims features overlapping deletions and marks them /pseudo. Only 100%-frequency mutations are applied by
>    default; for polymorphism runs, ask for a frequency threshold (`-p` applies all).
> 3. Add breseqy-inferred events that breseq left as unassigned junctions: IS insertions from junction pairs
>    (`effects._jc_insertion`; write MOB records with repeat_name, strand and duplication_size, or INS records
>    carrying the element sequence copied from its annotated copy if gdtools can't find the element by name) and
>    junction-inferred deletions (DEL). These are inferences, so list them with checkboxes for the user to accept.
> 4. Place non-reference DNA: run breseq with `unmapped_reads/nonreference_contigs.fasta` as junction-only
>    references, read the junctions joining contig ends to the chromosome, and insert the contig there (INS).
>    Contigs that don't join the chromosome (plasmids) become extra LOCUS records (circular if the contig's ends
>    overlap).
> 5. Clean up gdtools' output: refresh `/translation` for every changed CDS (and use A1's genetic-code fix),
>    keep gdtools' /pseudo on disrupted genes and add a /note saying what happened ("87% deleted by DEL_1"),
>    remove the qualifiers gdtools adds (/accession, /phase, /type, /name) so the file stays close to the
>    original, add a `misc_feature` with a /note at each applied change, set the DEFINITION and date, and write
>    `coordinate_map.tsv` (old → new positions, from applied.gd).
> 6. Verify: offer to re-run breseq with the new reference on the same reads (coverage limited to ~40× for speed).
>    A perfect match reports no mutations and no unassigned junctions except known repeats. Show anything left
>    over and offer to apply it (repeat until clean).
> Done when: for ES_P1 and ESZ_I1, the verification run reports 0 mutations; the new GenBank opens in Biopython
> and keeps every original locus tag; `genbank_check` finds no problems in it.

### D2. Keep the updated reference in sync with the report (P2, S)
> After D1, the report should link to the updated GenBank, and Compare should be able to use it as a new baseline
> (e.g. ancestor → evolved lines). Store which run and options produced it in its header COMMENT. Done when:
> a Compare run against an updated reference shows only the new mutations.

---

## Already done (for reference)
Figure pages per group, links in breseq's index.html, InterPro domains with a pre-run check, GenBank/FASTA
checker and fixer (`_breseqy` copies), duplicate locus-tag fix in the GFF reader, full read-file integrity check,
network/USB/cloud drive detection with copy, keep-awake, post-run mapping/coverage QC, low-coverage note,
unmapped-read analysis with built-in assembly, dark-mode text, tooltips. See section 11 of the user guide.
