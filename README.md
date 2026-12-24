# Epigenome-Wide DNA Methylation Analysis of Psychological Trauma (PTSD)

## 1. Clinical & Biological Background

Chronic psychological stress and trauma leave measurable molecular imprints on the human genome through epigenetic modifications, particularly DNA methylation. Understanding how psychological stress alters immune and neurobiological gene regulation bridges the gap between psychiatry and somatic medicine, paving the way for precision medicine and targeted biomarkers.

In this project, I performed a secondary bioinformatics analysis of peripheral blood DNA methylation profiles from patients with Post-Traumatic Stress Disorder (**PTSD**, <i>n</i> = 23) compared to trauma-exposed healthy controls (<i>n</i> = 83), using publicly available data from NCBI GEO (**GSE21282**).

## 2. Methodology & Analytical Pipeline

The analysis was implemented in Python using `pandas`, `scipy`, and `matplotlib`:

1. **Data Preprocessing (`analysis.py`):** Parsed the series matrix (`GSE21282`) across 27,578 CpG sites, separating PTSD cases from healthy controls using sample metadata annotations.
2. **Statistical Testing:** Computed group mean methylation levels (β-values), mean methylation differences (Δβ = Mean<sub>PTSD</sub> - Mean<sub>Control</sub>), and two-sample Welch's T-test (<i>P</i>-values) for each CpG site.
3. **Gene Annotation:** Mapped significant CpG probes to human gene symbols and chromosomal locations using platform **GPL8490**.
4. **Visualization (`plots.py`):** Generated a high-resolution Volcano Plot highlighting differentially methylated loci.

## 3. Key Findings
<img src="volcano_plot.png" alt="Volcano Plot of DNA Methylation in PTSD" width="700">

### Top Differentially Methylated Genes

| CpG ID | Gene Symbol | Chromosome | Δβ (PTSD - Control) | P-value | Epigenetic Direction |
| :--- | :--- | :---: | :---: | :---: | :--- |
| cg20833786 | MRGPRX3 | 11 | -0.0977 | 8.3 × 10⁻⁵ | Hypomethylated |
| cg26200585 | PRX | 19 | +0.0921 | 1.6 × 10⁻⁴ | Hypermethylated |
| cg01356829 | IL12RB2 | 1 | -0.0940 | 1.7 × 10⁻⁴ | Hypomethylated |
| cg09799873 | NDUFA7 | 19 | -0.0704 | 2.0 × 10⁻⁴ | Hypomethylated |
| cg19812619 | ITGB7 | 12 | +0.0823 | 2.9 × 10⁻⁴ | Hypermethylated |
| cg10202457 | NMNAT2 | 1 | -0.0646 | 4.1 × 10⁻⁴ | Hypomethylated |
| cg18463686 | CLEC5A | 7 | -0.0797 | 4.5 × 10⁻⁴ | Hypomethylated |

## 4. Clinical & Pathophysiological Interpretation

From a medical perspective, the top differentially methylated genes cluster into three interconnected physiological axes:

* **Neuro-Immune & Inflammatory Activation (`IL12RB2`, `CLEC5A`, `ITGB7`):** Significant hypomethylation of `IL12RB2` (interleukin-12 receptor subunit beta-2) and `CLEC5A` suggests heightened pro-inflammatory signaling and Th1 immune activation, whereas hypermethylation of `ITGB7` (integrin subunit beta-7) points to altered lymphocyte migration and mucosal immune regulation in trauma-affected individuals.
* **Sensory & Peripheral Nerve Integrity (`MRGPRX3`, `PRX`, `NMNAT2`):** Alterations in `MRGPRX3` (linked to neuro-immune sensory crosstalk), `PRX` (Periaxin, essential for myelin maintenance), and `NMNAT2` (critical for axonal survival) highlight the interplay between chronic stress and neurobiological maintenance.
* **Mitochondrial Energy Metabolism (`NDUFA7`):** Hypomethylation of `NDUFA7` (Complex I subunit) points toward altered cellular bioenergetics and oxidative stress adaptation under chronic psychological load.

## 5. Repository Structure

* `analysis.py`: Python script for data parsing, Welch's T-test, and gene annotation.
* `plots.py`: Python script for generating the Volcano Plot visualization.
* `volcano_plot.png`: High-resolution output figure.
