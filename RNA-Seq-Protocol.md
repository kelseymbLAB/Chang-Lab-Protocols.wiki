Welcome to the Chang Lab RNA-Seq Analysis Protocol!

**File formats**

Count File:
* Gene IDs are leftmost column, each gene has its own row, there are no duplicates
* Individual samples are the other columns with their SampleID being in row 1, and gene counts are in the following rows

Metadata File:
* Row 1 contains variable names (treatment/condition/cell type/etc)
* Column 1 contains Sample IDs. Column 2 contains SampleIDs again under variable name (SampleIDs)
* Samples are rows, so each sample's unique conditions are then placed in its row under the corresponding variable name

We will be using DESeq2 to analyze our data and ggplot2 for visualization

Set your working directory and load your libraries
```
setwd('/your/wd/here')
library(DESeq2)
library(ggplot2)
library(dplyr)
library(pheatmap)
library(RColorBrewer)
```

Load count matrix and meta data
```
countdata <- read.csv("LactoRNAseqCountFile_manuscript.csv", row.names = 1)
meta <- read.csv('LGG_RNASeq_meta.csv', row.names = 1)
```

Generate your DESeq object from your data. The 'design = ~' arguement is used to explain how the gene counts depend on the variables in your metadata. design = ~ variable1 + variable2 + variable3 etc includes multiple variables, while you can use design = ` variable1:variable2 to include the interaction between variables
```
deMat <- DESeqDataSetFromMatrix(countData = countdata,
                                colData = meta,
                                design = ~ media)
```

Remove gene rows with minimal information, i.e. counts less than 10, for a minimal number of samples. Choose a minimal number of samples by identifying your smallest group size. There are 4 samples in each of my groups, so I picked 4.
```
nrow(deMat)
smallestGroupSize <- 4
keep <- rowSums(counts(deMat) >= 10) >= smallestGroupSize
deMat <- deMat[keep,]
nrow(deMat)
```

Use Variance Stabilizing Transformation for count normalization. Blind should = False to utilize the experimental design (aka design =)
```
vsd <- vst(deMat, blind = FALSE)
```

Generate Euclidean distances to measure similarity between samples
```

```