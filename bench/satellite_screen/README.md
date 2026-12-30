# Phage-satellite screen of the detected long InDels (2026-11-09)

shuai (2026-11-09): "check our detected indels, are there phage satellites? how to define phage satellites".
Plan and rubric: docs/DESIGN.md "Phage satellites"; numbers and the candidate table:
ladder/reports/satellite_screen_2026-11-09.md. Data: /groups/banfield/projects/multienv/findel/satellites/2026-11-09/
(README there). finddel/ is untouched; the `phage_satellite` class for `finddel annotate` is a proposal in the report.

Order (env `finddel`; every script takes `--root` / `--out`, defaults to the 2026-11-09 folder):

1. `collect_elements.py` (steps 1-2): every complete InDel >= 5 kb (INS / DEL / REP, not LOWER_BOUND / BND /
   symbolic, DEL < 100 kb, no upper bound) of the batch run (CPR / DPANN / human, the >= 10 kb annotated records plus
   the 5-10 kb records cut fresh from VCF + genome), the phage run, susan_nc / susan2_nc, the curated Saccharibacteria
   round (cross-sample and single-sample arms) and the legacy run2 figure set (flag `legacy_mapping`). Proteins: bakta
   where annotate ran, pyrodigal (meta) otherwise, written gembase-style (`E00001_0001`). mmseqs easy-cluster
   (95 % identity, 80 % bidirectional coverage) groups the identical element seen from several genomes / samples.
   Outputs elements/{elements.tsv, elements.fna, proteins.faa, proteins.tsv, clusters.tsv}.
2. `scripts/run_satellite_screen_slurm.sh` (steps 3-4): hmmsearch of all proteins against the 143 SatelliteFinder
   profiles (db/satellite_finder/models/satellite_profiles.hmm, copied out of the container; Sid / Ash / PLE markers
   have no Pfam family) and the full Pfam 36 (GA cut-offs); SatelliteFinder 0.9.1 (container
   db/satellite_finder/satellite_finder_0.9.1.sif, `apptainer run -c --no-home`) P4 / PICI / cfPICI / PLE in gembase
   mode, linear topology. SatelliteFinder is POSITIVE evidence only: it misses elements above ~20 kb (Rossignol et al.
   2026 report it missed their 72 kb PICJI); its wrapper exits 1 after writing best_solution.tsv (a pandas indexing
   error in its own summary step), the table is complete.
3. `struct_markers.py` (step 4b): fold-level markers of the curated Saccharibacteria elements from the existing
   structure-aided annotation (hhblits / ESMFold / foldseek, curated_cpr struct_annot/protein_annotation.tsv), mapped
   onto our proteins by coordinate overlap and copied to the identical cluster members. Fold-only TerS hits on
   proteins that carry a named HTH / recombinase domain are dropped (the shared HTH fold).
4. `call_satellites.py` (step 5): the deterministic call. Module = the chain of marker genes (integrases, core
   markers, regulators) from an integrase, consecutive members <= 10 genes apart (SatelliteFinder's
   inter_gene_max_space); virion genes inside the module or within 5 genes forbid it. satellite = integrase + >= 2 core
   marker categories + no forbidden gene; satellite_helper_composite / satellite_with_cargo when the element holds
   more; PICJI pattern (> 20 kb, tyrosine integrase at an end, alpA + primase, no virion, no conjugation module);
   satellite_like_unproven = one core marker. Outputs calls.tsv, modules.tsv.
5. `helper_evidence.py` (step 6): att direct repeats, tRNAscan-SE on the element, circle-junction reads (BAM reads
   near the site + the site's recruited reads vs last 2 kb + first 2 kb), geNomad proviruses of the carrier genome,
   free phages of the same sample (batch/phage manifest, jumbo > 200 kb). Output evidence.tsv, evidence/<element>/.
6. `report.py`: the tables of the report (counts per set and call, the candidate table, families, controls).

Controls (satellites/2026-11-09/controls/): SatelliteFinder on the whole genomes of infant_2_11_C (the P4 module of
REP_113 is NOT found, as expected for the composite), infant_18_3_C (the PICI of DEL_18 found at genes 1060-1077) and
infant_21_8_C (a complete cf-PICI at 1.09-1.10 Mb, a fixed element distinct from the polymorphic PICI REP_59).

The phage set at any size (2026-11-09, INS / DEL / REP only): `collect_elements.py --sets phage --all-records
--min-len 0 --prefix P --out <root>/phage_all_sizes/elements`, then `sbatch scripts/run_satellite_screen_slurm.sh
<root>/phage_all_sizes/elements <root>/phage_all_sizes/hmm <root>/phage_all_sizes/satellitefinder` and
`call_satellites.py --root <root>/phage_all_sizes`. Rows: complete records, the reference side of every REP, the
tails of LOWER_BOUND records (flag column); records < 5 kb take the whole genes overlapping them.

## Mobile elements INSIDE phage genomes (2026-11-12, shuai: "we could classify as possible phage satellites but finding them in phages themselves")

A second question on the same universe (`phage_all_sizes/`, nothing recomputed): not "does the InDel carry a known
satellite module" (the rule above, made for bacterial chromosomes; 0 in the phage set) but "does a piece of a phage
genome behave like an independent mobile element". Rubric: docs/DESIGN.md "Mobile elements inside phage genomes";
numbers: ladder/reports/phage_inside_screen_2026-11-12.md; data
/groups/banfield/projects/multienv/findel/satellites/2026-11-12_phage_inside/ (README there). finddel/ untouched.

Order (env `finddel`, OUT = the data folder, CODE = a `git archive` copy of the commit under OUT/code/):

1. `phage_inside_screen.py tasks` : per-sample element FASTAs + OUT/context/tasks.tsv.
2. `sbatch -c 12 --array=1-N%6 --export=ALL,CODE=$CODE scripts/run_phage_inside_screen_slurm.sh context $OUT` : the
   sample's assembly mapped onto its elements (group D, second context; seconds per sample).
3. `hmmsearch --cut_ga --domtblout $OUT/promge.domtbl db/promge/hmm/subfamilies_all.hmm <src>/elements/proteins.faa`
   (recombinase subfamilies, seconds on the login node).
4. `sbatch -c 12 --export=ALL,CODE=$CODE scripts/run_phage_inside_screen_slurm.sh evidence $OUT` : end repeats (the
   whole repeat, not only the 60 bp att test), TIR, tRNA at a boundary, circle-junction reads (group B / C).
5. `phage_inside_screen.py cluster` : mmseqs clusters of the complete elements (one element, one class).
6. Part B, is a reference "phage" itself a satellite: `phage_genome_modules.py build`, then
   `sbatch -c 12 scripts/run_satellite_screen_slurm.sh $OUT/genomes/elements $OUT/genomes/hmm $OUT/genomes/satellitefinder`
   (110k proteins x Pfam 36, about an hour), `call_satellites.py --root $OUT/genomes`, `phage_genome_modules.py judge`.
7. `phage_inside_screen.py call` : screen.tsv (one row per complete record, every counter behind the call),
   tails_excluded.tsv (the 84 LOWER_BOUND tails with their placement in the assembly), summary.tsv.

Controls: `--src <the 2026-11-09 root> --only E00441,E00553,E00555,E00556,E00560 --out $OUT/controls` runs the known
PICI and P4 elements of the human set through the same stages (they must come out as candidates with the
`satellite_like` label); the 25 records `finddel annotate` calls IS_transposon must land in `is_or_transposon`, the
TerS block exchanges and cow_bioreactor_2_2465_C REP_7 in `module_exchange`, the infant_2_109_C tails on the host
chromosome infant_2_6_C.
