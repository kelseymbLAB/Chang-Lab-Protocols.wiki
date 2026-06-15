Welcome to the FASTQ to Figure RNA-Seq analysis pipeline for the Chang Lab!

This pipeline was built for Prokaryotic transcriptomic analysis using data from the (insert citation here) paper on LGG, and SRA data found at  https://www.ncbi.nlm.nih.gov/sra/PRJNA907027. If you're using a different Prokaryote, just switch out the reference files to your microbe of interest. Download the .fna and .gtf for LGG here: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000026505.1/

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

Files will be dropped in the bowtie2_output directory. CP your .gtf file into this directory and CD into it. Now generate your feature count table. -a denotes annotation file, -o is the output file you're generating, -T is threads, -p says that they're paired end reads, -B indicates that both reads must align, -C excludes chimeric reads, -t denotes feature type, and -g says how to group features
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

Save results as df, you won't need these again, just good to have
```
res_df <- as.data.frame(res)
res_df$Geneid <- rownames(res_df)

write.csv(res_df, "Your_Results_Title.csv", row.names = FALSE)
```

Normalize the counts and save as a file, again you won't need these but good to have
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

We are now done with R. Clear your brain and switch to python, as we are now about to map the model genes to our annotated genes.

# Mapping

Open Python and make sure your model, .gtf, and LGG_expression_by_condition.csv, and a list of the genes in your model that you pulled from the tabular copy are in your working directory. I named my list model_gene_table.csv. You must first identify the common IDs between the model and .gtf file. I built a bridge to go from the RNA-seq → protein_id (WP_...) → model refseq_id → model gene ID. This model contains refseq_id and KEGG_ID, so I am using both IDs for mapping to provide maximum coverage. I will first use refseq_ids and parse the .gtf to get the information important for mapping to the model, aka the protein_id.

```
import cobra
model = cobra.io.read_sbml_model("iGR384.xml")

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

#load in 'Gene List' sheet from iGR384 tabular copy then merge based on protein_id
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

112 genes were missing using protein_ids, so to check what genes are missing:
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

# Score Reactions

To generate our reaction scores, we are going to use portions of Juan's script.
```
from itertools import chain
from statistics import stdev
import re
import warnings
# Import visualization modules
import seaborn as sns
import matplotlib.pyplot as plt
# Modeling
from optlang.symbolics import Zero
from cobra.util.solver import add_cons_vars_to_problem
from cobra import Reaction, Metabolite
from cobra.medium.annotations import excludes, sbo_terms
from cobra.medium import is_boundary_type
from optlang.symbolics import Zero
from cobra.flux_analysis.variability import flux_variability_analysis
from cobra.flux_analysis.loopless import loopless_solution
import json
import numpy as np

model = cobra.io.read_sbml_model("iGR384.xml")

with open("gene_expr_RPMI.json") as f:
    gene_expr_RPMI = json.load(f)

with open("gene_expr_YAMC.json") as f:
    gene_expr_YAMC = json.load(f)

expr_df = pd.DataFrame({
    "RPMI": gene_expr_RPMI,
    "YAMC": gene_expr_YAMC
})

expr_df = expr_df.apply(pd.to_numeric, errors="coerce")

expr_log2 = np.log2(expr_df + 1)

def calc_gene_score(df):
    """
    Calculates the gene scores in a dataframe

    Parameters
    ----------
    df : pd.DataFrame
        dataframe that contains the expression data.
    axis : int
        the axis where the gene labels are.

    Returns
    -------
    gc_df : pd.DataFrame
        Dataframe where the expression data is transformed to gene scores.

    """
    df_c = df.copy()
    t_bounds = df_c.unstack().quantile([0.25,0.75])
    df_t = df_c.mean(axis=1)
    df_t.mask(df_t<t_bounds[0.25],t_bounds[0.25],inplace=True)
    df_t.mask(df_t>t_bounds[0.75],t_bounds[0.75],inplace=True)

    df_c = df_c.div(df_t,axis=0) + 1
    gc_df = np.log10(df_c) * 5
    gc_df = gc_df.mean(axis=1)
    return gc_df

def find_group_end(l):
    """
    This function finds the closing parenthesis for the open parenthesis present
    in the 0th position in the given list
    
    Parameters
    -------------
    l : list
        List representation of a GPR. The 0th item must contain a parenthesis
    
    Returns
    -------------
    group_end : int
        Position of the closing parenthesis.
    
    """
    pos_open = [i for i,j in enumerate(l) if "(" in j]
    pos_close = [i for i,j in enumerate(l) if ")" in j]
    
    i = 0
    go = True
    
    while go:
       if len(pos_open)==1 or i==len(pos_close)-1:
           go = False
       else:
           q_pos = pos_close[i]
           if pos_open[1]>q_pos:
               go=False
           else:
               pos_open.pop(1)
               i+=1
               go=True
    
    group_end = pos_close[i]
    return group_end

def eval_gpr(gpr_list,vals):
    """
    Recursive function
    
    Compares the expression of the first gene in the list against the expression
    of all the genes after.

    Parameters
    ----------
    gpr_list : list
        list representation of a reaction's gene protein rule. gpr must be 
        a non empty list
    vals : dict
        dictionary where the keys are the genes present in the GPR and the 
        values are their corresponding gene expression.

    Returns
    -------
    res : float
        Evaluated comparison of the given gene gpr_list
    """
    # Enforce that gpr_list must be not empty
    if len(gpr_list)==0:
        raise Exception("Empty list was given")
        
    # If the first value has a parenthesis then gene val is the result of one
    # run of the recursive gpr_eval
    if "(" in gpr_list[0]: # Perform recursion inside parenthesis first
        group_end = find_group_end(gpr_list) # Find the closing parenthesis
                                            # corresponding to the first open pa>
        group = gpr_list[1:group_end] # Group and evaluate gpr inside parenthesis
        gene_val = eval_gpr(group,vals)
        gpr_list = gpr_list[group_end:] # Find what remains after the closing
                                        # parenthesis
        if "or" not in gpr_list and "and" not in gpr_list: 
            # Stop recursion if no more operations left  
            return gene_val
    else:
        gene_val = vals[gpr_list[0]]
    op = gpr_list[1]
    remain = gpr_list[2:]

    # Break recursion if only one value remains
    if len(remain)==1:
        remain_val = vals[remain[0]]
        if op=="or":
            return max(gene_val,remain_val)
        elif op=="and":
            return min(gene_val,remain_val)
        else:
            raise Exception("unrecognized operation")
            
    # Otherwise start/continue recursion
    if op=="or":
        res = max(gene_val,eval_gpr(remain,vals))
    elif op=="and":
        res = min(gene_val,eval_gpr(remain,vals))
    else:
        raise Exception("unrecognized operation")
    return res

def calc_rxn_score(score,model):
    """
    Calculates the evidence score of a all reactions in the model
    
    This function will loop through all the reactions in the given model, and 
    find the associated genes. Then, it will find the scores associated with the
    genes. If a gene does not have a score, it will be given score=0. If a 
    gene does have a score but the score is 0, it will be given score=-1e-6. If
    a reaction does not have any genes, it will be given score=0
    
    Reaction evidence will be calculated using the eval_gpr function

    Parameters
    ----------
    score : pd.Series
        Series containing the scores for all genes.
    model : cobra.core.Model
        Recon

    Returns
    -------
    rxn_scores : pd.DataFrame
        Dataframe containing the reactions, their GPRs,  and the evidence score.

    """
# Intiate the output dataframe
    rxns = model.reactions.list_attr("id")
    rxn_scores = pd.DataFrame(index=rxns,columns=["gpr","score"])
    # Change score=0 into score=-1e-6
    new_score = {str(i):(j if j!=0 else -1e-6) for i,j in score.items()}
    # loop through every reaction
    for rxn in rxns:
        # Find the genes and the gpr
        rxn_object = model.reactions.get_by_id(rxn)
        genes = [i.id for i in rxn_object.genes]
        rxn_sc = 0
        # Only evaluate GPRs if there are multiple genes
        if len(genes)>1:
            # Find the scores associated with the rxn genes
            gene_vals = {i:new_score.get(i,0) for i in genes}
            gpr = rxn_object.gene_reaction_rule
            rxn_scores.at[rxn,"gpr"] = gpr
            gpr = re.sub(" \(|\("," \( ",gpr)
            gpr = re.sub("\) |\)"," \) ",gpr)
            gpr = gpr.strip()
            gpr_list = gpr.split(" ")
            gpr_list = [i for i in gpr_list if i!="" and i!=" "]
            # print(f"gpr list is {gpr_list}")
            rxn_sc = eval_gpr(gpr_list, gene_vals)
        if len(genes)==1:
            # If there is only one gene, get its value
            g = genes[0]
            gpr = rxn_object.gene_reaction_rule
            rxn_scores.at[rxn,"gpr"] = gpr
            rxn_sc = new_score.get(g,0)
        rxn_scores.at[rxn,"score"] = rxn_sc
    return rxn_scores

gene_scores = calc_gene_score(expr_log2)
rxn_scores = calc_rxn_score(gene_scores, model)
rxn_scores.to_csv('rxn_scores.csv')

```

We can proceed to GIMME

# GIMME
IMPORTANT: You MUST set_dm and save a new .xml before running GIMME. To do this with RPMI:
```
import set_dm_usage_RPMI.py
set_dm(model, 'RPMI')
write_sbml_model(model, "iGRupdate.xml")
```

Now open MATLAB and make sure you have your model in the correct media and your rxn_scores.csv in your working directory.
```
addpath(genpath('/path/to/cobratoolbox'))
addpath('/path/to/matlab/in/gurobi/folder') %%mine is addpath('/Library/gurobi1302/macos_universal2/matlab')

initCobraToolbox(false)

changeCobraSolver('gurobi','LP')
changeCobraSolver('gurobi','MILP')

%% Load model

model = readCbModel('iGRupdate.xml');

model.c(:) = 0;
model = changeObjective(model, 'curated_biomass');

%% Load reaction score file

T = readtable('rxn_scores.csv');

scoreRxns = string(T{:,1});
scoreVals = T.score;

% IMPORTANT:
% Empty GPR means no expression evidence, not zero expression.
% GIMME paper treats missing data as unpenalized.
emptyGPR = cellfun(@isempty, T.gpr);
scoreVals(emptyGPR) = NaN;

%% Map scores to model.rxns

rxnScores = nan(length(model.rxns),1);

for i = 1:length(model.rxns)
    idx = find(scoreRxns == string(model.rxns{i}));

    if ~isempty(idx)
        rxnScores(i) = scoreVals(idx(1));
    end
end

fprintf('Model reactions: %d\n', length(model.rxns));
fprintf('Reactions with expression scores: %d\n', sum(~isnan(rxnScores)));
fprintf('Reactions treated as missing/unpenalized: %d\n', sum(isnan(rxnScores)));

%% Threshold sweep

thresholds = linspace(0, 2, 50);

nRxns = zeros(length(thresholds),1);
growth = zeros(length(thresholds),1);
totalInconsistency = zeros(length(thresholds),1);
maxFlux = zeros(length(thresholds),1);

for i = 1:length(thresholds)

    t = thresholds(i);

    % Missing data gets score = threshold, so penalty = 0
    scoresTmp = rxnScores;
    scoresTmp(isnan(scoresTmp)) = t;

    % Run GIMME
    tissueModel = GIMME(model, scoresTmp, t);

    % FBA
    sol = optimizeCbModel(tissueModel);

    nRxns(i) = length(tissueModel.rxns);
    growth(i) = sol.f;
    maxFlux(i) = max(abs(sol.x));

    % Map scores to retained reactions
    [tf, loc] = ismember(tissueModel.rxns, model.rxns);

    tissueScores = nan(length(tissueModel.rxns),1);
    tissueScores(tf) = scoresTmp(loc(tf));

    % Paper-based inconsistency coefficient
    c = max(0, t - tissueScores);
    c(isnan(c)) = 0;

    % Total inconsistency = sum c_i * |v_i|
    totalInconsistency(i) = sum(c .* abs(sol.x), 'omitnan');

    fprintf('Threshold %.3f: rxns = %d, growth = %.6f, maxFlux = %.6f, inconsistency = %.6f\n', ...
        t, nRxns(i), growth(i), maxFlux(i), totalInconsistency(i));

end
```

Once you have completed the threshold sweep, we need to determine what the right threshold is. Generate the following figures and inspect them.
```
figure;
plot(thresholds, nRxns, '-o');
xlabel('GIMME threshold');
ylabel('Number of reactions');
title('Reactions vs threshold');
grid on;

figure;
plot(thresholds, growth, '-o');
xlabel('GIMME threshold');
ylabel('Growth');
title('Growth vs threshold');
grid on;

figure;
plot(thresholds, totalInconsistency, '-o');
xlabel('GIMME threshold');
ylabel('Total inconsistency score');
title('Inconsistency score');
grid on;
```

The right threshold should cut the minimum amount of reactions while maintaining high or stable growth and a minimized inconsistency score. Once you have determined your threshold, set it and save your model.
```
threshold = YourNumberHere;

scoresFinal = rxnScores;
scoresFinal(isnan(scoresFinal)) = threshold;

RPMI_GIMME_model = GIMME(model, scoresFinal, threshold);

solFinal = optimizeCbModel(RPMI_GIMME_model);

fprintf('\nFinal RPMI GIMME model\n');
fprintf('Threshold: %.2f\n', threshold);
fprintf('Reactions: %d\n', length(RPMI_GIMME_model.rxns));
fprintf('Growth: %.6f\n', solFinal.f);

save('RPMI_GIMME_model.mat', 'RPMI_GIMME_model')

writeCbModel(RPMI_GIMME_model, ...
    'format', 'sbml', ...
    'fileName', 'RPMI_GIMME_model.xml');
```

