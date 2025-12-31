# Gene Expression in native and invasive *Cottus* species
A case study on the rivers Sieg and Broel


Student: Ronja Rösner
Matricle Number: 5677507

<div style="page-break-after: always;"></div>

## Introduction & Background
Fish of the species *Cottus rhenanus* inhabit the river drainages of the rive Rhine and Meuse in Germany. They are small, bottom-dwelling fish that prefer clear, cool water and a substrate of stone.
*Cottus perifretum* on the other hand inhabits the English Channel and the rivers Moselle and Sieg in Germany. These fish prefer small streams and medium-sized rivers. The split of these two lineages predates the glaciation cycles in europe from around a million years ago.
In 1990, a new variant of *Cottus* was discovered in the river Rhine itself [5] - seemingly a hybrid between *C. rhenanus* and *C. perifretum*. This was somewhat surprising in that neither of the parent species are found in big rivers such as the Rhine, which have a very different environment then the small streams or medium rivers that the parent species usually inhabit.
Consequently, it was hypothesized that the *Cottus* hybrids might have some traits that neither of their parents possess, something that makes them uniquely capable of living in such a different ecosystem.

In a study from the late 2010s, tissue samples were taken from both *C. rhenanus* (subsequently referred to as RHE) and the new, invasive hybrid (from now on referred to as INV). The sampling occurred from April of 2017 until around February of 2018 on a total of nine individual sampling days. Fish were sampled from the rivers Sieg and Broel. The Broel (mostly RHE), is a tributary river of the Sieg (mostly INV), which itself is a tributary of the Rhine. Since *C. perifretus* does not occur in the sampling areas, that species was excluded from the study.
These samples were processed in the lab to extract gene expression values, which could then be analysed. This analysis is what was done in this course.

### Questions
A few questions were raised from the background information and the dataset: 
1. Are there any significant differences  in gene expression both between RHE and INV and over the year?
2. Which genes or groups of genes show differences and what do they do?
3. When compared to a water temperature curve, do the thermals of the water seem to have an influence on gene expression?

## Methods
The data were supplied by the teachers of this course and consisted of two tables, containing:
- expression values for 17,549 genes
- metadata for the samples
    - sampling time in days since first sampling
    - replicate number
    - whether the sample was RHE or INV

In addition, an R script for the analysis was provided. All further analyis was either done in RStudio or the browser. The initial script was heavily modified during the course and later changed into several RMarkdown files for their improved legibility and superiour output capabilities. All figures, tables and the code produced for this study can be found on GitHub [7].

The analysis consisted of two main sections, which were broken up further into smaller chunks. An initial look at the data via principal component analysis, and a pipeline of several steps that enabled the identification of gene functions.

### Principal Component Analysis
To get a better overview over scope and general patterns in the dataset, a PCA was performed using `DESeq2`. The PCA was done over the whole dataset, once using species data to separate components, once using sampling times. 

<div style="page-break-after: always;"></div>

### From expression counts to GO-Terms
The next few steps all led into one another. It is required to filter the data, find the distances between data points and identify significant genes. These genes need to be clustered based on their similarity to one another - the resulting clusters can then be used to perform a GO-Term analysis.

#### Experimental Design
The provided data contained a lot of genes with low counts per million kilobases. These were filtered out using `edgeR` and subsequently normalized to relate the reads to each other.
To continue working with other packages, the genes with significant differences in their expression rate were identified. The package `maSigPro` provides several functions for this purpose. At first, a design matrix is generated from the metadata table. This is then used to fit a regression model onto the normalized counts, which is then converted into a regression fit for a time series experiment. From the timed regression model, significant differences in gene expression are identified a) over the entire range and b) for each group of INV and RHE.
Some early visualisation of the data was done by creating a dendrogram of rudamentary clusters in the data, and by making a venn diagram of the significant groups **(See figures x and y)**.

#### Clustering
After the data were cleaned up and prepared, the remaining genes could be clustered based on their similarity to each other. Two different clustering algorithms were tried initially: hierarchical clustering (hclust) and k-means clustering (kmeans). Since kmeans introduces an inherent element of randomness into the analysis, and because knowledge about the exact number of clusters (k) is beneficial when using kmeans, it was then decided to subsequently only use hclust.
A custom function was written to perform the clustering, again using functions from `maSigPro`. This function was iterated over a number of different values for k: from 3 to 9. After inspecting the results, it was decided to continue with ``k = 6``.
From the result of this clustering, patterns in the overall expression levels of the genes in the individual clusters can be identified. The plots were saved and the clusters exported for further use. Throughout different k values, two clusters stood out: cluster 1 was always the same, containing 46 genes, and there was almost always a second cluster with exactly 51 genes.

#### GO-Term analysis
With the clusters completed, GO-Terms can be extracted to reveal which functions the genes in the cluster are likely related to. All genes that did not have an ENSEMBL ID were filtered out for this step.
Two different approaches were used to archive this goal: the export of the relevant genes to text files, which were then uploaded to the g:Profiler website [6]; or an analysis directly in R using the package `gprofiler2`.
The first approach is more manual and time-consuming, while the second could provide results more quickly. Due to time constraints hindering the development process of the second approach, the final results of this study were mainly taken from the website.
The search for GO-Terms requires a background of gene names to search against. For this study, the background consisted of a list of all genes in the dataset that had an ENSEMBL ID - meaning that the name started with 'ENSG'. Initially, the target genes (the genes from the cluster in question) were removed from that background, but that gave only empty results and was not continued further.

#### Individual Gene Inspection
From the GO-Term analysis, the clusters 1 and 6 were identified as interesting for further study. From these, a number of 4 genes was chosen to inspect in detail. Expression plots were generated for each of these genes, showcasing their expression levels over time.
In addition, a literature review yielded more information about these particular genes.

<div style="page-break-after: always;"></div>

## Results

### Principal Component Analysis
The principal component analysis showed some clear patterns in the original data. The two clearest components were the species (RHE vs INV) and the sampling time. 

A significant split can be seen in the grouping between RHE and INV when mapping by population - the RHE population marked in red at the top, the INV population in blue at the bottom.

![Figure 1](data/images/PCA_plot_by_population.png)

> **Figure 1** - PCA of expression value counts, grouped by species

In the second PCA, the ordering of the components is much less clear. A grouping by sampling time seems to roughly split the data into two sections: the first 160 days after the first sampling and the remaining 137 days.

![Figure 2](data/images/PCA_plot_by_time.png)

> **Figure 2** - PCA of expression value counts, grouped by sampling time

In general, the PCA gave a good overview over the data, but could not provide any more specific insights.

### Clustering
After the initial clustering with k values in a range from three to nine, a k of six was chosen for the continued analysis. The mean expression values for these clusters are shown in Fig. 3. As mentioned before, Cluster 1 was consistent over all iterations of k. It shows a clear separation between RHE and INV, with expression values being overall higher in the INV populations.

![Figure 2](data/images/clusterplots_hclust_k6_p2.jpg)

> **Figure 3** - Mean expression values of gene clusters generated with hierarchical clustering, k = 6. Expression is shown over time for RHE (red) and INV (green) for the nine sampling days.

Clusters three, five and six share a similar curve with one another, with expression values starting in the medium range in April, then rising during the summer and drastically decreasing in Winter.
Clusters two and four show a trend of low expression values in April and throughout the summer, then rising high in the winter. This is more extreme in cluster two than in cluster four, while cluster four shows some more distinct separatation between INV and RHE.

### GO-Term enrichment analysis
Analysis of which genes are overrepresented in any given set of genes showed some interesting patterns. Two clusters were chosen for further study:

![Figure 4](data/images/gostplots_hclust_k6_clusters1&6_annotated.jpg)

> **Figure 4** - Manhattan-like plots of overrepresented GO-Terms for the clusters 1 and 6

**Cluster 1** was chosen for the strong difference in expression values between the two populations.
The most relevant GO-Term in cluster one was GO:0051726 (regulation of cell cycle, p = 0.0686), with some other interesting terms being:
- GO:1990009 (retinal cell apoptotic process, p = 0.3624)
- GO:0097474 (retinal cone cell apoptotic process, p = 0.3624)

**Cluster 6** was chosen for the strong temporal differences in expression values.
The most relevant GO-terms in cluster six were:
- GO:0042383 (sarcolemma, p = 0.0086)
- GO:0048854 (brain morphogenesis, p = 0.1481)
- GO:0045296 (cadherin binding, p = 0.4627)

### Individual Gene Analysis
From every cluster, two genes with interesting GO-Terms were chosen for further analysis. These will be referred to in the text as G1-G4. Gene expression plots were generated for each gene to show the expression values over time.

#### Cluster 1
G1 (fkbp11, [ENSGACG00000000743](https://biit.cs.ut.ee/gplink/l/aQXQ6B3-3R7)) is associated with cellular responses to hormone stimuli, specifically estrogen. [1]
G2 (dync1li1, [ENSGACG00000005992](https://biit.cs.ut.ee/gplink/l/alfEbH8l7Qn)) is generally associated with apoptopic processes (cell death) in the retinal cells and retinal cone cells. It is predicted to be involved in motor protein activity. [2]

In both genes from cluster 1, the expression values for INV are generally higher than for RHE, with one exception being the first sampling of G1. The expression values for RHE on G1 are moderately high in spring, then see a pattern of falling and rising over the rest of the year, with a general trend downwards towards the winter. G2 in RHE shows a low expression throughout the entire year. For INV, G1 shows low expression early in the year, with values rising in the summer and falling again towards the winter. The opposite pattern can be observed for G2, where values are high in the early year, fall during the summer and rise again in the winter.

![Figure 5](data/images/geneplots_cluster1.jpg)

> **Figure 5** - gene expression for the two chosen genes from cluster 1, with RHE in yellow and INV in blue

#### Cluster 6
G3 (pcdh19, [ENSGACG00000017467](https://biit.cs.ut.ee/gplink/l/avq7rdVYxQc)) seems to be associated with the regulation of neuronal, synaptic and nervous system processes as well as brain morphogenesis and cadherin binding. [3]
G4 (sgcd, [ENSGACG00000020815](https://biit.cs.ut.ee/gplink/l/amGJtFfkvSe)) is associated with swim bladder inflation, maturation and development as well as somatic muscle development and the sarcolemma. [4]

The expression values for RHE and INV in the two genes from cluster 6 generally match one another, with low values in spring that rise high in the summer and fall towards the winter. The expression values for INV are marginally higher than those of RHE.

![Figure 6](data/images/geneplots_cluster6.jpg)

> **Figure 6** - gene expression for the two chosen genes from cluster 6, with RHE in yellow and INV in blue
 
<div style="page-break-after: always;"></div>

## Discussion
There are definite differences in the gene expression between RHE and INV, as seen in the expression plots above. Though there are clusters where the expression values over the year follow similar trends in both populations, there are also some clusters with a strong divergence between RHE and INV over the entire year (see Figure 3). This can be seen in Cluster 1, where the expression values are constantly higher for INV than they are for RHE. The two individual genes from that cluster match that pattern as well (see Figure 5). Combining this information with the strong separation between populations in the PCA result (see Figure 1) could indicate that there are differences in gene expression between the two populations that are independent of the time of year.

This is, however, not true for all genes, as a strong temporal influence can be seen in certain clusters. Again, the PCA result displays some difference between groups based on timing (see Figure 2), though this is not a strong indicator. Inspecting the cluster plots shows these differences much better, with expression values sometimes varying drastically between seasons. An example for this is Cluster 6, with low values in spring, high values in summer, and low values in winter.

Information about the selected genes was limited and rarely related to fish. This makes inferring any reliable conclusions about their function and the possible consequences on hybrid specialisation difficult. With this, some careful suggestions can be made:
Both G1 and G2 are involved in the regulation of cell cycles. G1 (fkbp11) is involved in cellular responses to estrogen stimulus, its expression values rise in the summer. This could indicate involvement in reproductive processes, particularly in the INV population. G2 (dync1li1) is associated with retina cell apoptose and the regulation of the mitotic spindle organization.
Both G3 and G4 are associated with animal development. G3 (pcdh19) enables cadherin binding activity and is involved in brain morphogenesis and other neurological processes, while G4 (sgcd) is involved in the regulation of muscle fiber and swim bladder development. Both of these genes have a strong seasonal variance and higher expression values during the summer.

![Figure 7](data/images/2016_water_temperature.png)

> **Figure 7** - variance in water temperature in the rivers Sieg (pink) and Broel (blue) [8]

This variance in gene expression matches the changes in water temperature surprisingly well (see Figure 7). It seems that for some of these clusters, a rise in temperature goes along with a rise in gene expression.

### Conclusions
It is not possible at this time to unravel the complex interactions between genes and the effects of when they are expressed based on the evidence available. What can be said is that there are distinct differences in the gene expression between the populations of *C. rhenanus* and the invasive *Cottus*. There can also be significant differences in gene expression over the year.


## References
[1] ZFIN, ‘ZFIN Gene: fkbp11’. Accessed: Dec. 31, 2025. [Online]. Available: https://zfin.org/ZDB-GENE-030616-357
[2] ZFIN, ‘ZFIN Gene: dync1li1’. Accessed: Dec. 31, 2025. [Online]. Available: https://zfin.org/ZDB-GENE-030131-4108
[3] ZFIN, ‘ZFIN Gene: pcdh19’. Accessed: Dec. 31, 2025. [Online]. Available: https://zfin.org/ZDB-GENE-030131-4218
[4] ZFIN, ‘ZFIN Gene: sgcd’. Accessed: Dec. 31, 2025. [Online]. Available: https://zfin.org/ZDB-GENE-030131-3684
[5] A. W. Nolte, J. Freyhof, K. C. Stemshorn, and D. Tautz, ‘An invasive lineage of sculpins, Cottus sp. (Pisces, Teleostei) in the Rhine with new habitat adaptations has originated from hybridization between old phylogeographic groups’, Proceedings of the Royal Society B: Biological Sciences, vol. 272, no. 1579, pp. 2379–2387, Sept. 2005, doi: 10.1098/rspb.2005.3231.
[6] ‘g:Profiler – a web server for functional enrichment analysis and conversions of gene lists’. Accessed: Dec. 31, 2025. [Online]. Available: https://biit.cs.ut.ee/gprofiler/gost
[7] R. Rösner, Evolutionary Transcriptomics - Final Report. (Dec. 31, 2025). Accessed: Dec. 31, 2025. [Online]. Available: https://github.com/cd-mirsekaja/evolutionary-transcriptomics-final-report
[8] A. Nolte, ‘Transcriptomics of adaptation in an emerging hybrid species’, 2025.
