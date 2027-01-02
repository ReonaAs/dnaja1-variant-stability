# DNAJA1 variant stability at matched residue positions

How different are the stability scores of alanine (A) and glycine (G) substitutions at the **same position** in the assayed DNAJA1 fragment?

Across 55 complete position pairs, the mean A-minus-G score difference is **+0.6115 kcal/mol**. Each position contributes one difference. The positive mean describes this set of positions in this fragment. The assay measures stability in a cell-free proteolysis experiment; cellular chaperone function was outside its scope.

![DNAJA1 position differences and mean intervals under three working models](results/paired_stability.png)

Teal and orange points show positive and negative differences. Ticks at the bottom of the first panel retain the locations of excluded native A/G residues (gray) and the incomplete pair (orange).

## Reproduce the pairs

1. From the [ProteinGym v1.3 substitution archive](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip), extract `DNJA1_HUMAN_Tsuboyama_2023_2LO1.csv`. Save the [assay reference table](https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv) alongside it.
2. Run the command below with base R. It writes a table of eligible positions and a one-row summary to the output folder.

```sh
Rscript pair_positions.R DNJA1_HUMAN_Tsuboyama_2023_2LO1.csv DMS_substitutions.csv results
```

The script validates each finite single substitution against the reference fragment and the reported mutated sequence. Nine of 65 positions already contain A or G, so only 56 positions allow both substitutions. Position 7 lacks an observed L7G score and remains visible as an incomplete row. The mean uses the other 55 positions. [Position table](results/eligible_positions.csv) · [Summary](results/summary.csv)

## How sensitive is the mean to the uncertainty model?

The paired t interval is **0.4381 to 0.7849 kcal/mol**, conditional on treating position-level differences as independent with a common mean. The sequence block bootstrap gives **0.4300 to 0.7989** with three-residue blocks and **0.4163 to 0.8230** with five-residue blocks. Each uses 50,000 resamples. Blocks follow the full 65-residue sequence; a mask keeps unobserved differences out of the resampled mean. [Interval table](results/intervals.csv)

```sh
Rscript -e 'install.packages("boot", repos="https://cloud.r-project.org")'
Rscript estimate_difference.R results/eligible_positions.csv results
Rscript plot_results.R results
```

The block analysis probes sensitivity to short-range sequence dependence. These intervals are conditional on their respective models and concern positions within the assayed fragment. They do not propagate per-variant measurement uncertainty or capture all possible dependencies in the folded structure.

## What does a difference in kcal/mol mean?

For this assay, the score is on the change in unfolding free energy scale. Unfolding free energy is the free energy of the unfolded state minus that of the folded state, so a larger value means unfolding is less favorable. The author’s wild-type reference cancels when subtracting G from A at the same position. The mean A-minus-G difference therefore describes thermodynamic stability in the assayed fragment under the study’s experimental model.

The audit matched all **2,264 processed rows** by assayed amino-acid sequence to the raw table. Each ProteinGym score agreed with the median author `ddG_ML_float` within 10⁻¹² kcal/mol. For all **55 complete pairs**, subtracting the medians of the absolute `dG_ML_float` values gave the same A-minus-G difference within that tolerance. [Audit summary](results/score_audit.csv)

To reproduce the audit, extract the DNAJA1 assay CSV from the [raw ProteinGym v1.3 archive](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/substitutions_raw_DMS.zip) into a separate directory so it keeps its original name. The second argument is the processed assay from the pairing step.

```sh
Rscript audit_score_scale.R substitutions_raw_DMS/DNJA1_HUMAN_Tsuboyama_2023_2LO1.csv DNJA1_HUMAN_Tsuboyama_2023_2LO1.csv results/eligible_positions.csv results/score_audit.csv
```

### Does the flanking sequence affect the mean?

Some variants have raw estimates from constructs with different flanking sequences. The audit identifies the flank whose wild-type median matches the processed score offset, then recomputes the same 55 pairs using only estimates with that flank. Four raw records from the paired variants are excluded in this check, and all 55 pairs remain complete. The mean changes from **+0.6115** to **+0.6104 kcal/mol** (−0.0011 kcal/mol). This check tests the sensitivity of the observed mean to pooling flanks in this dataset. [Audit summary](results/score_audit.csv)

## Where are the paired sites in the structure?

The 65-residue assay fragment maps to chain A residues 6–70 in [PDB 2LO1](https://www.rcsb.org/structure/2LO1). Among the 55 complete pairs, the deposited annotations place 41 in alpha helices, 4 in another helix class and 10 outside annotated helices. The group means are descriptive. [Summary by annotation](results/structure_by_annotation.csv) · [Site table](results/structure_by_position.csv)

Download [2LO1 as a PDB file](https://files.rcsb.org/download/2LO1.pdb) and run the mapping in base R. For each site, the output includes the median count across 20 NMR conformers of fragment Cα neighbours within 8 Å and more than two residues away along the sequence.

```sh
Rscript map_structure.R 2LO1.pdb results/eligible_positions.csv results
```

### Exploratory contact analysis

Across the same 55 positions, the fitted A-minus-G difference increases by **0.1135 kcal/mol per additional median Cα contact** (R² = **0.142**). The HC3 95% interval is **0.0291 to 0.1979 kcal/mol per contact** and assumes independent positions. Fixed blocks of three or five residues provide a sensitivity check for short-range sequence dependence. [Slope and intervals](results/exploratory_contact_slope.csv)

```sh
Rscript explore_contacts.R results/structure_by_position.csv results
```

The course analysis added this comparison after inspecting the data. The contact count summarizes the reference structure; the result describes an association within this fragment. The 20 conformers contribute to each site's median contact count, leaving 55 observations in the regression.

### Does one position drive the fitted slope?

The same script refits the model 55 times, omitting one position at a time. Slopes range from **0.0977** (omitting position 9) to **0.1333** (omitting position 30) kcal/mol per contact. Position 30 also has the largest Cook's distance (**0.190**). The positive slope survives every single-position omission in this fragment. This diagnostic addresses sensitivity to individual observations. Shared sequence and structural dependencies still matter for inference. [Influence table](results/contact_influence.csv)

![Exploratory contact regression and leave-one-out slopes, with positions 9 and 30 highlighted](results/contact_diagnostics.png)

The right panel uses a zoomed slope axis to show differences among refits. Each point drops one position and reuses the other 54, so the points describe sensitivity to omissions. Run `Rscript plot_contact_diagnostics.R results` to regenerate the figure from the published tables.

## Origin and contributions

This is a portfolio adaptation of Keyi Zhao’s ENV221 statistical analysis at Xi’an Jiaotong-Liverpool University. The coursework used a same-position A/G comparison. Codex assisted with adapting the R workflow and checking that all 55 differences and the three reported intervals match the archived analysis. The experimental measurements come from [Tsuboyama et al. (2023)](https://doi.org/10.1038/s41586-023-06328-6); the processed scores come from ProteinGym. The original course audit matched the scores to medians of the authors’ unfolding free-energy changes for the same assayed sequences. Positive A-minus-G values favor A in this assay.
