
# Transcriptional sex difference analysis

In these reports, we highlight several common pitfalls in -omics data analysis when comparing the response to a certain condition or treatment across two populations, such as the effects of stress on males versus females. We reveal how flawed analyses can lead to erroneous conclusions. Ultimately, we provide a rigorous reference analysis using a large RNA-seq dataset, to demonstrate that the transcriptional response to acute stress is highly conserved between males and females.

### [Pitfall 1: Over-interpretation of the overlap of differentially-expressed genes](01_DEG_overlaps.html)

To test how stress affects gene expression differently in two sexes, a simple approach frequently presented in the literature is to separate the dataset by sex, test for a difference in gene expression upon stress in males on one side and females on the other, and then compare the statistically significant Differentially Expressed Genes (DEGs) upon stress obtained in the two analyses, for instance through a Venn diagram. One could be tempted to draw conclusions based on the different number of DEGs between two sexes, and/or the fraction of the intersection of DEGs. However, conclusions of sex differences drawn from these observations are often ill-founded.
  
### [Pitfall 2. Reference bias, and the misinterpretation of model coefficients](02_baseline_bias.html)

In factorial models, regression coefficients can be easily misinterpreted because their meaning depends on the chosen reference group. A common mistake is to treat the ConditionStress coefficient as the overall effect of stress, when it actually represents the stress effect only in the baseline sex. Selecting genes based on such coefficients introduces a reference-dependent selection bias that can create the illusion that one sex responds more strongly than the other, a manifestation of regression-to-the-mean rather than a true biological difference. Such selection bias can stem not only from the misinterpretation of the model's terms, but also from the experimental design, for instance if one first performs an experiment in males before repeating it in females, looking specifically at the genes shown to respond in the first experiment will create the very same kind of bias.

### [Pitfall 3. Dilution bias from asymmetric regression](03_regression_model.html)

A natural approach to assess whether the overall transcriptional response is stronger in one group is to regress logFCs upon stress in one sex against another, and estimate how much the slope deviates from 1 (Δ = slope - 1). Three regression methods are compared: ordinary least-squares (OLS), iteratively re-weighted least squares (IWLS) regression, and Deming regression.

### [Pitfall 4. Taking descriptive discrepancies for significant group differences](04_descriptive_pitfall.html)

Genes often appear to respond more strongly in one group than another when comparing fold changes, rankings, or visualization-based summaries. However, such descriptive differences are frequently driven by sampling variability and selection bias rather than true biological differences, especially in small datasets. Robust conclusions about group-specific responses require formal statistical tests, such as interaction analyses, rather than relying on apparent discrepancies in effect size, gene rankings, or methods like RRHO alone.

### [Pitfall 5: Placing too much confidence in small datasets](05_small_dataset_confidence.html)

Standard interaction tests in small transcriptomic datasets often lack statistical power, resulting in both false negatives and potentially unrobust positive findings.

### [Pitfall 6: Assuming that interactions represent differential regulation &<br>Reference interaction analysis](reference_analysis.html)

In this section, we provide a robust meta-analysis of a large RNA-seq dataset consisting of 122 mice under Forced Swim Stress (FSS) paradigm. In this reference analysis, we use contrast-based approach. In Supplementary Note 1, we will discuss coefficient-based approach. The two approaches would give us fairly similar results.
  
### [Supplementary Note 1: Coefficient-based approach](supplement_reference_analysis_coefficient_approach.html)

The results presented in the reference interaction analysis were from the contrast-based approach. The same biological questions can also be addressed using the coefficient-based approach. In this section, we repeat the analyses using a coefficient-based formulation of the same experimental design. 

### [Supplementary Note 2: Reassessing the effects of acute stress on the translatome of hippocampal neurons](https://github.com/ETHZ-INS/stressTRAPreanalysis)

Here, we outline the re-analysis of two GEO datasets, GSE100579 and GSE131972, both of which are investigating the effect of acute stress on the translatome (TRAP-seq) of CA3 pyramidal neurons in the mouse hippocampus.

### [Supplementary Note 3: Acute restraint stress (ARS) data analysis](supplement_ARS_analysis.html)
  
In this section, we conducted an interaction analysis on Acute Restraint Stress (ARS) data from Waag et al., 2025, to assess whether the sex:stress interaction DEGs identified in the FSS paradigm extend beyond a single experimental paradigm.
