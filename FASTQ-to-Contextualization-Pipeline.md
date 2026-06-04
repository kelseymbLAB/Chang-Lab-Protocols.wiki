Welcome to the FASTQ to Figure RNA-Seq analysis pipeline for the Chang Lab!

This pipeline was built for Prokaryotic transcriptomic analysis using data from the (insert citation here) paper on LGG, and SRA data found at  https://www.ncbi.nlm.nih.gov/sra/PRJNA907027. If you're using a different Prokaryote, just switch out the reference files to your microbe of interest.

To begin this pipeline, you must have the following files downloaded to the same directory:
* **Reference genome FASTA .fna**
* **Reference annotation features .gtf**
* **Paired end sample sequence .fastq.gz**

_This pipeline was built to utilize an HPC with Slurm and Bowtie2 installed. Bowtie2 was utilized for this pipeline because it is splice-unaware._


# Alignment
First, we need to build a Bowtie2 index to allow Bowtie2 to quickly map our reads. The .fna file you downloaded contains the genomic sequence used for this process.
```
bowtie2-build GCF_000026505.1_ASM2650v1_genomic.fna LGG_index
```

We then need to download our sample data and arrange it to be read by the align script. The files will likely have the same sample name and then _1/_2 to denote pairs. Arrange sample names alphabetically for the script to run seamlessly.

Once the files are downloaded and the LGG_index is generated, submit the align.sh script to Slurm to align the paired reads and generate .bam files. Before submitting, change the #SBATCH --array= line to = the number of sample .fastq.gz you are working with\

```
sbatch align.sh
```

Files will be dropped in the bowtie2_output directory. CP your .gtf file into this directory and CD into it. Now generate your feature count table. -a denotes annotation file, -o is th e output file you're generating, -T is threads, -p says that they're paired end reads, -B indicates that both reads must align, -C exlcudes chimeric reads, -t denotes feature type, and -g says how to group features
```
featureCounts \
  -a genomic.gtf \
  -o LGG_featureCounts.txt \
  -T 8 \
  -p -B -C \
  -t gene \
  -g gene_id \
  *.bam
```
# Average Expression Profiling
Now that we have a featureCounts file, we need to turn it into a count matrix. Download the LGG_featureCounts.txt locally and open RStudio (alternatively, open an interactive R session in the HPC if you'd prefer to continue working there)

Once in RStudio, read the table
```
setwd('/your/wd/here')
library(DESeq2)

counts <- read.delim("LGG_featureCounts.txt",
                     comment.char = "#",
                     check.names = FALSE)

head(counts)
```

The table has additional info, so lets create a df only containing the counts
```
count_matrix <- counts[, 7:ncol(counts)]
rownames(count_matrix) <- counts$Geneid

head(count_matrix)
dim(count_matrix)
```

The sample names are probably long, so its best to shorten them to something more understandable. You can do this by changing the colnames in consecutive order to a vector of names.
```
colnames(count_matrix) <- c("RPMI_1", "RPMI_2", "RPMI_3",
                            "YAMC_1", "YAMC_2", "YAMC_3")
```

Now generate your metadata. My data only has one important condition, so I only need to make one column. If you have other conditions, just generate additional columns that match up with each sample. Alternatively. you can take your metadata from an .xlsx, convert to .csv, and open as a df as long as SampleIDs are rows and columns are conditions.
```
coldata <- data.frame(
  row.names = colnames(count_matrix),
  media = c("RPMI", "RPMI", "RPMI",
                "YAMC", "YAMC", "YAMC")
)

coldata
```

Generate your DESeq object from your data. The 'design = ~' arguement is used to explain how the gene counts depend on the variables in your metadata. design = ~ variable1 + variable2 + variable3 etc includes multiple variables, while you can use design = variable1:variable2 to include the interaction between variables
```
deMat <- DESeqDataSetFromMatrix(countData = count_matrix,
                                colData = coldata,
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

Set your reference condition as the control
```
deMat$media <- relevel(deMat$media, ref = "RPMI")
```

Run DESeq2
```
deMat <- DESeq(deMat)
```

Extract results, order them based on p-value, and inspect
```
res <- results(deMat)
res <- res[order(res$padj), ]
head(res)
summary(res)
```

Save results as df
```
res_df <- as.data.frame(res)
res_df$Geneid <- rownames(res_df)

write.csv(res_df, "Your_Results_Title.csv", row.names = FALSE)
```

Normalize the counts and save as a file
```
norm_counts <- counts(deMat, normalized = TRUE)
write.csv(norm_counts, "LGG_normalized_counts.csv")
```

And finally make separate average expression profiles for each condition:
```
RPMI_expr <- rowMeans(norm_counts[, coldata$condition == "RPMI"])
YAMC_expr <- rowMeans(norm_counts[, coldata$condition == "YAMC"])

expr_by_condition <- data.frame(
  Geneid = rownames(norm_counts),
  RPMI = RPMI_expr,
  YAMC = YAMC_expr
)

write.csv(expr_by_condition, "LGG_expression_by_condition.csv", row.names = FALSE)
```

We are now done with R for a long time!! Woohoo! Clear your brain and switch to python, as we are now about to map the model genes to our annotated genes.

# Mapping

Open Python and make sure your model, .gtf, and LGG_expression_by_condition.csv, and a list of the genes in your model that you pulled from the tabular copy are in your working directory. I named my list model_gene_table.csv. You must first identify the common IDs between the model and .gtf file. I built a bridge to go from the RNA-seq → protein_id (WP_...) → model refseq_id → model gene ID. This model contains refseq_id and KEGG_ID, so I am using both IDs for mapping to provide maximum coverage. I will first use refseq_ids and parse the .gtf to get the information important for mapping to the model, aka the protein_id.

```
import cobra
model = cobra.io.read_sbml_model("iGR413.xml")

for g in list(model.genes)[:20]:
    print(g.id)
    
import pandas as pd
import re

#generate mapping table by loading in mapping file and grabbing protein_id
genes = {}
cds = {}

with open("genomic.gtf") as f:
    for line in f:
        if line.startswith("#"):
            continue

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        feature = parts[2]
        attr_text = parts[8]

        def get_attr(name):
            m = re.search(rf'{name} "([^"]*)"', attr_text)
            return m.group(1) if m else ""

        if feature == "gene":
            locus = get_attr("locus_tag")
            genes[locus] = {
                "gene_id": get_attr("gene_id"),
                "locus_tag": locus
            }

        if feature == "CDS":
            locus = get_attr("locus_tag")
            cds[locus] = {
                "protein_id": get_attr("protein_id")
            }

rows = []

for locus in genes:
    row = genes[locus].copy()
    row.update(cds.get(locus, {"protein_id": ""}))
    rows.append(row)

mapping = pd.DataFrame(rows)

print(mapping.head())

#load and inspect expression table generated in R
expr = pd.read_csv("LGG_expression_by_condition.csv")
expr_map = expr.merge(mapping, left_on="Geneid", right_on="gene_id", how="left")
print(list(model.genes)[:10])

#load in 'Gene List' sheet from iGR413 tabular copy then merge based on protein_id
model_table = pd.read_csv("model_gene_list.csv") #414 rows
expr_model = expr_map.merge(
    model_table[["Abbreviation", "refseq_id"]],
    left_on="protein_id",
    right_on="refseq_id",
    how="inner"
)

expr_model = expr_model.rename(columns={"Abbreviation": "model_gene"})
expr_model = expr_model.groupby("model_gene")[["RPMI", "YAMC"]].max()
print(expr_model) #302 rows, missing 112 genes
```

112 genes were missing using refseq_ids, so to check what genes are missing:
```
#check missing genes
matched_genes = set(expr_model.index)
all_model_genes = set(model_table["Abbreviation"])
missing_model_genes = all_model_genes - matched_genes
missing = model_table[
    model_table["Abbreviation"].isin(missing_model_genes)
]

missing[["Abbreviation", "refseq_id", "kegg_id", "Description"]].head(30)
missing["refseq_id"].isna().sum()
missing["refseq_id"].eq("").sum()
gtf_proteins = set(mapping["protein_id"].dropna())
missing["refseq_in_gtf"] = missing["refseq_id"].isin(gtf_proteins)
missing["refseq_in_gtf"].value_counts()


expr_geneids = set(expr["Geneid"])

missing["refseq_in_expression"] = missing["refseq_id"].isin(expr_geneids)

missing["refseq_in_expression"].value_counts()
```

I can map more if i use KEGG_IDs, so you can go back in and merge the maps.

```
#change mapping function to look for old_locus_tag (KEGG tag)
rows = []

with open("genomic.gtf") as f:
    for line in f:
        if line.startswith("#"):
            continue

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        if parts[2] != "gene":
            continue

        attr_text = parts[8]

        def get_attr(name):
            m = re.search(rf'{name} "([^"]*)"', attr_text)
            return m.group(1) if m else ""

        rows.append({
            "gene_id": get_attr("gene_id"),
            "gene_name": get_attr("gene"),
            "locus_tag": get_attr("locus_tag"),
            "old_locus_tag": get_attr("old_locus_tag")
        })

mapping = pd.DataFrame(rows)

mapping["kegg_from_old_locus"] = mapping["old_locus_tag"].apply(
    lambda x: "lrh:" + x if x != "" else ""
)

mapping.head()

#merge mapping file based on kegg_id
expr_map = expr.merge(
    mapping,
    left_on="Geneid",
    right_on="gene_id",
    how="left"
)

#merge model to mapping file
expr_model_kegg = expr_map.merge(
    model_table[["Abbreviation", "kegg_id", "refseq_id", "Description"]],
    left_on="kegg_from_old_locus",
    right_on="kegg_id",
    how="inner"
)

expr_model_kegg = expr_model_kegg.rename(columns={"Abbreviation": "model_gene"})
expr_model_kegg_final = expr_model_kegg.groupby("model_gene")[["RPMI", "YAMC"]].max()

print(expr_model_kegg_final.shape)
expr_model_kegg_final.to_csv("LGG_expression_mapped_to_model_genes_KEGG.csv")
gene_expr_RPMI = expr_model_kegg_final["RPMI"].to_dict()
gene_expr_YAMC = expr_model_kegg_final["YAMC"].to_dict()
mapping.to_csv("LGG_gene_mapping.csv", index=False)

expr_map.to_csv("LGG_expression_with_mapping.csv", index=False)
import json

with open("gene_expr_RPMI.json", "w") as f:
    json.dump(gene_expr_RPMI, f)

with open("gene_expr_YAMC.json", "w") as f:
    json.dump(gene_expr_YAMC, f)
cobra.io.write_sbml_model(model, "LGG_model_with_annotations.xml")
```






Now on to the fun part, visualization!

Use Variance Stabilizing Transformation for count normalization. Blind should = False to utilize the experimental design (aka design =). Then plot your PCA.
```
vsd <- vst(deMat, blind = FALSE)

pca_data <- plotPCA(vsd, intgroup = "media", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p <- ggplot(pca_data, aes(PC1, PC2, color = media, label = name)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_classic()

print(p)
```
<img width="566" height="349" alt="image" src="https://github.com/user-attachments/assets/46b5fcd0-d977-4b89-8bc6-c79126bc8806" />



