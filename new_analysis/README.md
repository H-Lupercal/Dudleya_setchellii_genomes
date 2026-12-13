# Dudleya expanded organelle analysis

CP (chloroplast) and MT (mitochondrial) have separate launchers and results. Both use the same code within each step so their methods do not drift. Nothing in this workflow reads `previous_analysis/` or GPS coordinates.

From this directory, create and activate the environment:

```sh
micromamba env create --strict-channel-priority -f environment.yml
micromamba activate dudleya-expanded
```

## 01 Callable alignments (preparation for both lab tasks)

Provide the local cohort manifest with `sample`, `population`, `r1`, and `r2` columns. The workflow reads only those libraries, not the surrounding FASTQ folders. It also needs a combined mapping FASTA with records named `chloroplast` and `mitochondria`, and BEDs that match that FASTA. Supply those inputs explicitly; no path into the old project is hardcoded.

For the previous organelle method as a starting point, the reference inputs are `organelle_combined.fa`, `chloroplast_unique_eligibility_sites.bed`, `chloroplast_population_sites.bed`, and `mitochondria_repeat_mask.bed`. Export the reviewed reference inputs to your chosen input location before running these examples. Do **not** reuse the old cohort's final mitochondrial high-confidence BED: MT site support is recalculated with the new depth-eligible samples.

```sh
bash 01_callable_alignments/cp/run.sh --manifest /path/to/samples.local.tsv \
    --reference /path/to/organelle_combined.fa \
    --eligibility-bed /path/to/chloroplast_unique_eligibility_sites.bed \
    --analysis-bed /path/to/chloroplast_population_sites.bed \
    --output-dir /path/to/results/alignments
bash 01_callable_alignments/mt/run.sh --manifest /path/to/samples.local.tsv \
    --reference /path/to/organelle_combined.fa \
    --exclude-bed /path/to/mitochondria_repeat_mask.bed \
    --output-dir /path/to/results/alignments
```

`fastp` trims and filters pairs, BWA-MEM maps against the combined reference, SAMtools marks duplicates and measures breadth, and BCFtools supplies pileup likelihoods and joint haploid calls. Both organelles compete during mapping even when running just one launcher. Separate runs repeat mapping rather than requiring or reusing the other organelle's results. Depth eligibility defaults to at least 5 reads at 80% of the organelle's eligible positions. This is distinct from the already applied whole-genome cohort exclusions. For CP, the breadth BED and the analysis BED are separate: the analysis can retain one inverted-repeat copy. For MT, repeats are excluded and retained intervals default to at least 50 bases long with depth ≥5 in at least 80% of depth-eligible libraries. See `--help` for the settings and `settings.json` for their actual values.

The main outputs are `callable_alignment.fa` and `eligible_samples.tsv`. Missing, low-quality, and out-of-mask calls are `N`, not copied from the reference. The alignment retains the reference coordinate grid and confident invariant bases. `sample_qc.tsv` records eligibility and exclusions; `included_sites.bed` lists retained intervals; `alignment_summary.json` reports alignment length, called and variable columns, and mask totals. FASTP reports, target BAMs, BCFs, and command logs stay in the output directory for audit. No output directory is overwritten. Use a new path for any rerun.

## Downstream inputs

Use each organelle's `callable_alignment.fa` for the steps below. Use its `eligible_samples.tsv` for Step 03, so FASTA IDs and metadata match exactly. An externally generated FASTA and matching population TSV can also be used. Do not pass a SNP-only FASTA to the built-in full-alignment p-distance or π calculations.

## 02 Organelle trees and distances (lab task 2)

```sh
# JC is an example, not a recommendation for the expanded cohort.
bash 02_organelle_trees/cp/run.sh --alignment /path/to/cp.fa --model JC \
    --compute-p-distance --output-dir /path/to/results/trees
bash 02_organelle_trees/mt/run.sh --alignment /path/to/mt.fa --model JC \
    --compute-p-distance --output-dir /path/to/results/trees
```

The scripts write IQ-TREE's `ml.treefile` and report. The example also writes `p_distance.tsv`, `differences.tsv`, `sites_compared.tsv`, and the Neighbor Joining tree `nj.nwk`. Hard-call p-distance is differences divided by jointly callable A/C/G/T sites. It is not a genotype-likelihood distance and should not be described as equivalent to the nuclear analysis. An undefined pair is written as `nan`; NJ rejects matrices with undefined distances. To use distances calculated separately, replace `--compute-p-distance` with `--distance-matrix /path/to/matrix.tsv`. Use a symmetric square TSV with first column `sample_id` and matching row and column IDs in the same order. Set `--ufboot` and `--shalrt` explicitly for the desired branch-support analysis.

## 03 Population genetics (lab task 3)

```sh
bash 03_population_genetics/cp/run.sh --alignment /path/to/cp.fa \
    --metadata /path/to/cp-samples.tsv --output-dir /path/to/results/popgen
bash 03_population_genetics/mt/run.sh --alignment /path/to/mt.fa \
    --metadata /path/to/mt-samples.tsv --output-dir /path/to/results/popgen
```

Each organelle gets `nucleotide_diversity.tsv`, `hudson_fst.tsv`, and `summary.tsv`. Within-population π includes sites callable in all samples in that population, including invariant sites. Hudson FST uses all available calls at biallelic sites with at least two haploid calls per population, pools the numerator and denominator before dividing, and retains negative estimates. The summary weighs each defined population (π) or population pair (FST) equally. No migration model is imposed or Nm reported.

Every launcher creates a new `cp/` or `mt/` subdirectory under its output path and refuses to overwrite a prior run. Run the tests in the activated environment with `python -m unittest discover -s tests -v`.
