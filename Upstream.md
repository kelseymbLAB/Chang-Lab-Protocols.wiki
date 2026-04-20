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
