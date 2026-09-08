# S4/S5 Correctness Fix Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Correct supported-tree contraction after taxon restriction and restore the approved jointly-callable nucleotide-diversity denominator for population resampling.

**Architecture:** Determine supported restricted splits on the full tree before pruning, resolving duplicate induced splits with the strongest-edge rule used by the canonical pipeline. Generate each resampled diversity row with a packed-bitset implementation proven equivalent to canonical `callable_nucleotide_diversity`, so all six sample pairs use the same jointly-callable positions without rescanning full alignments for every draw.

**Tech Stack:** Python 3.14, Biopython, NumPy, pytest, the existing canonical `organelle_pipeline.popgen` library, and the supplementary provenance runner.

---

### Task 1: Correct restricted-tree support contraction

**Files:**
- Modify: `supplementary_analysis/pipeline/src/dudleya_supplement/comparative.py`
- Test: `supplementary_analysis/pipeline/tests/test_execution_contract.py`

- [x] **Step 1: Write the failing regression test**

Add a test containing nested weak and strong full-tree edges that induce the same split after one taxon is removed. Assert that the split remains in the support-contracted tree because the strongest inducing edge passes both thresholds.

- [x] **Step 2: Verify the test fails for the expected reason**

Run the focused pytest node and confirm that the induced split is absent under the prune-first implementation.

- [x] **Step 3: Implement strongest-edge restricted-split selection**

Collect every nontrivial split induced on the requested taxon set before pruning. For duplicate induced splits, retain the support pair with the greatest `(min(SH-aLRT, UFBoot), SH-aLRT, UFBoot)` tuple. Prune the display tree and contract nodes whose induced split is not in the supported set.

- [x] **Step 4: Verify the focused test passes**

Run the focused pytest node and confirm the retained split is present.

### Task 2: Use joint callability in S5 population resampling

**Files:**
- Modify: `supplementary_analysis/pipeline/src/dudleya_supplement/comparative_analysis.py`
- Test: `supplementary_analysis/pipeline/tests/test_execution_contract.py`

- [x] **Step 1: Write the failing regression test**

Add a four-sequence example in which pair-specific and jointly-callable denominators differ. Assert that the resampling row reports the canonical joint denominator and diversity.

- [x] **Step 2: Verify the test fails for the expected reason**

Run the focused pytest node and confirm the current pairwise aggregation returns the larger pair-specific denominator.

- [x] **Step 3: Implement population resampling through the canonical estimator**

Extract deterministic population-row generation and calculate every selected quartet with packed bitsets that match `callable_nucleotide_diversity`. Preserve the existing output schema and fixed seed/draw contract.

- [x] **Step 4: Verify the focused test passes**

Run the focused pytest node and confirm the denominator, differences, and diversity match the canonical estimator.

### Task 3: Regenerate and verify affected deliverables

**Files:**
- Regenerate: `supplementary_analysis/results/comparative/supplement-20260824-v26/**`
- Regenerate: `supplementary_analysis/reports/figures/supplement-20260824-v26/**`
- Regenerate: `supplementary_analysis/reports/manuscript_support/supplement-20260824-v26/**`
- Regenerate: `supplementary_analysis/provenance/runs/supplement-20260824-v26/{comparative_analyses,figures,reports,acceptance,canonical_guard_final}.json`
- Regenerate: `supplementary_analysis/provenance/manifests/supplement-20260824-v26.final_artifacts.tsv`

- [x] **Step 1: Run the focused and full test suites**

Run the supplementary focused tests followed by all canonical and supplementary tests in the pinned environment.

- [x] **Step 2: Commit source and tests so provenance records the fixing commit**

Commit the two code fixes and their regression tests before producing updated provenance.

- [x] **Step 3: Rerun the affected stage boundary and downstream packaging**

Rerun `comparative_analyses`, then `figures`, `reports`, `acceptance`, and `canonical_guard_final`; do not rerun canonical, metadata, identity, sensitivity, inheritance, or likelihood-mapping computations.

- [x] **Step 4: Verify regenerated values and package integrity**

Confirm RF is `65/97`, S5 uses joint-callability values, the claim matrix remains resolved, every manifest checksum verifies, and the canonical filesystem remains unchanged.

- [x] **Step 5: Commit regenerated artifacts and push `main`**

Review the complete diff, commit only the affected deliverables, and push the two commits to `origin/main`.
