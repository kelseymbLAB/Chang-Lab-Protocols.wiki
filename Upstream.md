Welcome to the FASTQ to Figure RNA-Seq analysis pipeline for the Chang Lab!

This pipeline was built for Prokaryotic transcriptomic analysis using data from the (insert citation here) paper on LGG, and SRA data found at  https://www.ncbi.nlm.nih.gov/sra/PRJNA907027. If you're using a different Prokaryote, just switch out the reference files to your microbe of interest.

To begin this pipeline, you must have the following files downloaded to the same directory:
* **Reference genome FASTA .fna**
* **Reference annotation features .gtf**
* **Paired end sample sequence .fastq.gz**

_This pipeline was built to utilize an HPC with Slurm and Bowtie2 installed. Bowtie2 was utilized for this pipeline because it is splice-unaware._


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