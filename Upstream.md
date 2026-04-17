```
bowtie2-build GCF_000026505.1_ASM2650v1_genomic.fna LGG_index
```

Once the LGG_index is generated, submit the align.sh script to slurm to align the paired reads and generate .bam files. We are using bowtie2 for alignment because it is meant for 
```
sbatch align.sh
```
