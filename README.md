# Integrative analysis of multi-omics data using MOFA (Multi-Omics Factor Analysis)
This project was part of my MSc studies at Lund University (Bioinformatics Research Project, 15 credits).

I used different combinations of omics data in this project. Here I use proteomics and metabolomics as an example.

These are my original project notes. The data are not included. I have not rerun the code for this README.

## The main steps
1. Process the proteomics and transcriptomics data in Bash.
2. Generate matrices with shared samples in Python.
3. Run MOFA in R.
   - 3.1 Train the model.
   - 3.2 Perform downstream analysis.
   - 3.3 Prepare the binary matrix in Python and run gene set enrichment analysis in R.

## Data
The data were collected from potatoes grown in southern Sweden (Borgeby) and northern Sweden (Umeå).

- **Transcriptomics** — Normalized gene expression matrix. Transpose the matrix first to match the samples.
- **Proteomics** — Normalized protein abundance matrix. Transpose the matrix first to match the samples.
- **Metabolomics** — The metabolites have already been identified. Normalize the data in R before running MOFA.

## 1. Process the proteomics and transcriptomics data in Bash
### Proteomics
Transpose the rows and columns.

```bash
# check the header
cat final_proteomics-matrix.tsv | head -1 | tr "\t" "\n" | cat -n
# 100 columns, including 95 samples
# 1	short_descr
# 2	query_short
# 3	pep_count
# 4	solanum_title
# 5	tair_title
# ...

# check the rows
cat final_proteomics-matrix.tsv | wc -l
# 2,694 rows, including 2,693 proteins and one header row

# extract the necessary columns
cat final_proteomics-matrix.tsv | cut -f 2,6-100 > prot.tsv
# check the header
cat prot.tsv | head -1 | tr "\t" "\n" | cat -n
# 96 columns in total

# save the column numbers in a file
cat prot.tsv | head -1 | tr "\t" "\n" | cat -n | cut -f 1 > prot_num.txt
# make a new directory
mkdir prot
# extract each column as a separate file and turn the line breaks into tabs
cat prot_num.txt | while read line ; do cut -f $line prot.tsv | tr "\n" "\t" > prot/$line.txt; done
cd prot
# add a blank line to each file
for file in *.txt ; do echo -e "\n" >> $file; done
# merge files
cat *.txt >> prot.txt
# delete blank lines
cat prot.txt | tr -s "\n" > ../prot.txt

# check the new file
cd ..
cat prot.txt | head -1 | tr "\t" "\n" | cat -n
# there is a blank column, so extract 1-2694 columns
cat prot.txt | cut -f 1-2694 > prot_new.txt
cat prot_new.txt | head -1 | tr "\t" "\n" | cat -n
cat prot_new.txt | wc -l
# 95 samples and 2,693 proteins
```

### Transcriptomics
Transpose the rows and columns in the same way.

```bash
# check the rows
cat final_transcriptome-matrix.tsv | wc -l
# 16,281 rows, including 16,280 genes and one header row
# check the header
cat final_transcriptome-matrix.tsv | head -1 | tr "\t" "\n" | cat -n
# 25 columns, including one ID column and 24 samples

# save the column numbers in a file
cat final_transcriptome-matrix.tsv | head -1 | tr "\t" "\n" | cat -n | cut -f 1 > tr_num.txt
# make a new directory
mkdir trans
# extract each column as a separate file and turn the line breaks into tabs
cat tr_num.txt | while read line; do cut -f $line final_transcriptome-matrix.tsv | tr "\n" "\t" > trans/$line.txt; done
cd trans
# add a blank line to each file
for file in *.txt ; do echo -e "\n" >> $file; done
# merge files
cat *.txt >> trans.txt
# delete blank lines
cat trans.txt | tr -s "\n" > ../trans.txt

# check the new file
cd ..
cat trans.txt | head -1 | tr "\t" "\n" | cat -n
# there is a blank column, so extract 1-16281 columns
cat trans.txt | cut -f 1-16281 > trans_new.txt
cat trans_new.txt | head -1 | tr "\t" "\n" | cat -n
cat trans_new.txt | wc -l
# 24 samples and 16,280 genes
```

## 2. Generate matrices with shared samples in Python
Here I use proteomics and metabolomics as an example. Replace the file names and paths with your own. Use `prot_new.txt` as the protein input.

```python
# set the working directory
import os
os.chdir('directory_path')
# read proteomics data from file
pro=open("protein_file","r")
# process proteomics dataset
pro_id=list()  # list of sample IDs
pro_value=list() # list of values
n=0
for line in pro:
    n=n+1
    if n==1:
        pro_head = line.split()[1:] # get the protein IDs from the header
    if n>=2:
        pro_id.append(line.split("\t")[0])
        pro_value.append(line.split("\t")[1:])
# read metabolomics data from file
# the metabolomics data are in three files
met1=open('metabolomics_data1',"r")
met2_POS=open('metabolomics_data2','r')
met2_NEG=open('metabolomics_data3','r')
# process metabolomics dataset 1
met1_id=list() # list of sample IDs
met1_value=list() # list of values
n=0
for line in met1:
    n=n+1
    if n==1:
        met1_head = line.split("\t")[3:]   # get the metabolite names from the header
    if n>=2:
        place=line.split("\t")[0] # get the sampling site
        if "Borge" in place:
            place="B"
        if "Ume" in place:
            place="U"
        variety=line.split("\t")[1] # potato variety
        var_num=line.split("\t")[2]
        var_num=var_num.strip("p") # remove the p prefix
        feature=line.split("\t")[3:] # values of different metabolites
        met1_value.append(feature)
        var_name=place+"_"+variety+"_"+var_num
        var_name=var_name.replace(" ","_").replace(":","-")  # create a sample ID
        met1_id.append(var_name)

# process metabolomics dataset 2
met2_POS_id=list()
met2_POS_value=list()

met2_NEG_id=list()
met2_NEG_value=list()

n=0
for line in met2_POS:
    n=n+1
    if n==1:
        met2_POS_head = line.split("\t")[5:] # get the metabolite names from the header
    if n>=2 :
        place=line.split("\t")[0] # get the sampling site
        if "orge" in place:
            place="B"
        if "Ume" in place:
            place="U"
        variety=line.split("\t")[1] # potato variety
        var_num=line.split("\t")[2]
        var_num=var_num.strip("p").strip("P") # remove the p or P prefix
        feature=line.split("\t")[5:] # values of different metabolites
        var_name=place+"_"+variety+"_"+var_num
        var_name=var_name.replace(" ","_").replace(":","-")  # create a sample ID
        met2_POS_id.append(var_name)
        met2_POS_value.append(feature)

n=0
for line in met2_NEG:
    n=n+1
    if n==1:
        met2_NEG_head = line.split("\t")[5:]  # get the metabolite names from the header
    if n>=2:
        place=line.split("\t")[0] # get the sampling site
        if "orge" in place:
            place="B"
        if "Ume" in place:
            place="U"
        variety=line.split("\t")[1] # potato variety
        var_num=line.split("\t")[2]
        var_num=var_num.strip("p").strip("P") # remove the p or P prefix
        feature=line.split("\t")[5:] # values of different metabolites
        var_name=place+"_"+variety+"_"+var_num
        var_name=var_name.replace(" ","_").replace(":","-") # create a sample ID
        met2_NEG_id.append(var_name)
        met2_NEG_value.append(feature)
# generate matrices with shared samples
# create new lists
pro_id_new=list()
pro_value_new=list()
met1_id_new=list()
met1_value_new=list()
met2_POS_id_new=list()
met2_POS_value_new=list()
met2_NEG_id_new=list()
met2_NEG_value_new=list()
# find the samples shared by all four tables and save their IDs and values in new lists
for a in pro_id:
    if a in met2_POS_id and a in met2_NEG_id and a in met1_id:
        id_index = pro_id.index(a)
        pro_id_new.append(a)
        pro_value_new.append(pro_value[id_index])
        met1_id_new.append(a)
        met1_value_new.append(met1_value[met1_id.index(a)])
        met2_POS_id_new.append(a)
        met2_POS_value_new.append(met2_POS_value[met2_POS_id.index(a)])
        met2_NEG_id_new.append(a)
        met2_NEG_value_new.append(met2_NEG_value[met2_NEG_id.index(a)])
# write a function to generate a new matrix of shared samples and output results
# the columns are samples and the rows are features
def generate_matrix_with_shared_samples(new_id,head,new_value,filename):
    name=str(filename) # the name of the output file
    out=open(name+".txt","w") # create output file
    new_matrix = list() # create a new list to store the matrix
    new_id.insert(0, "")  # leave the first cell blank
    new_matrix.append(new_id) # the first row contains the sample IDs
    for row in range(len(head)): # the first column contains the feature names
        new_row = list() # fill the matrix with values
        new_row.append(head[row])
        for i in range(len(new_value)):
            new_row.append(new_value[i][row])
        new_matrix.append(new_row)
    for element in new_matrix:   # write the new matrix to file
        line=""
        for m in range(len(element)):
            line=line+ element[m].strip()+"\t"
        out.write(line+"\n")
    out.close()
# use the function to write the final matrices
generate_matrix_with_shared_samples(pro_id_new, pro_head, pro_value_new, "prot")
generate_matrix_with_shared_samples(met1_id_new, met1_head, met1_value_new, "met")
generate_matrix_with_shared_samples(met2_POS_id_new, met2_POS_head, met2_POS_value_new, "met2_POS")
generate_matrix_with_shared_samples(met2_NEG_id_new, met2_NEG_head, met2_NEG_value_new, "met2_NEG")
```

### Prepare a binary matrix for gene set enrichment analysis in MOFA
I use this matrix in Step 3.3. I used [eggNOG-mapper](https://eggnog-mapper.embl.de/) to annotate the proteins and transcripts separately.

For proteins, download the protein sequences from [UniProt](https://www.uniprot.org/). For transcripts, download the potato coding sequences (CDS) from [Ensembl Plants](https://plants.ensembl.org/) and extract the sequences you need.

```python
# extract coding sequences using query IDs
transcript = open('query_ids',"r") # input query ID
cds = open('CDS_data',"r")  # input CDS data
out=open('output_file',"w")  # create output file

seq=''     # join the sequence lines and store each ID and sequence in a dictionary
seq_id=''
seq_dict={}
for line in cds:
    if '>' in line:
        seq_id=line.strip()
        seq_id = seq_id.split(" ")[0]
        seq=''
    if '>' not in line:
        line=line.strip()
        seq=seq+line
    seq_dict[seq_id]=seq

query=list()     # store the query IDs in a list
for line in transcript:
    line=line.strip()
    line=">"+ line
    query.append(line)

for tr in query:  # extract sequences based on query IDs and write to file
    if tr in seq_dict.keys():
        out.write(tr+"\n"+seq_dict[tr]+"\n")

out.close()
```

**Note:** Check the column names first. If a query has several terms, the commands below can put them on separate lines and leave some terms without a query ID. For the Python code, keep each ID and all its terms on one line, separated by tabs.

```bash
# check the eggNOG-mapper results
# check which columns contain GO terms and EC numbers
cat EggNOG_result.tsv | grep "#query" | tr "\t" "\n" | cat -n
# 21 columns in the original file
# extract GO terms
cat EggNOG_result.tsv | grep -v "#" | cut -f  10 | grep -v "-" | tr "|" "\t" | tr "," "\n" > GOs
# extract query IDs and the corresponding GO terms
cat EggNOG_result.tsv | grep -v "#" | cut -f 1,10 |  tr "," "\n" > query_GOs
# extract EC numbers
cat EggNOG_result.tsv | grep -v "#" | cut -f  11 | grep -v "-" | tr "|" "\t" | tr "," "\n" > ECs
# extract query IDs and the corresponding EC numbers
cat EggNOG_result.tsv | grep -v "#" | cut -f 1,11 |  tr "," "\n" > query_ECs
```

```python
# generate a binary matrix
# the columns are genes or proteins and the rows are annotation terms
f1=open('pathway_file',"r")   # read the terms from the file
my_list=list()
for line in f1:
    my_list.append(line.strip())

new_list=list()              # remove duplicate terms
for element in my_list:
    if element not in new_list:
        new_list.append(element)

f2=open('query_and_corresponding_pathway_file',"r")
query_id=list()  # list of query IDs
query_pathway=dict()  # store each ID and its terms in a dictionary
bi_value=list()  # list of new binary values
bi_pathway=dict()  # store each term and its binary values in a dictionary
for line in f2:
    query=line.split()[0]
    pathway = line.split()[1:]
    query_id.append(query)
    query_pathway[query]=pathway

for i in new_list:  # add 1 if the gene has this annotation and 0 if it does not
    bi_value=list()
    for j in query_pathway.keys():
        if i in query_pathway[j]:
            bi_value.append(int("1"))
        if i not in query_pathway[j]:
            bi_value.append(int("0"))
    bi_pathway[i]=bi_value

query_id.insert(0,"")

out=open('output_file',"w")
id_line=""
for a in query_id:
    id_line = id_line + a.strip() + "\t"   # write the header to file
out.write(id_line+"\n")

for m,n in zip(bi_pathway.keys(),bi_pathway.values()): # write binary matrix to file
    col_num = len(bi_value)
    line=""
    for k in range(0,col_num):
        line = line+(str(n[k])).strip()+"\t"
    out.write(m+"\t"+line+"\n")

out.close()
```

## 3. MOFA analysis in R
Here I use proteomics and metabolomics as an example.

### 3.1 Train the MOFA model in R

```r
# install MOFA2
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("MOFA2")
# load libraries
library(data.table)
library(MOFA2)
library(ggplot2)
# set working directory
setwd("directory_path")

# import data from file
# use read.table() to read the txt files
pro_data <- as.matrix(read.table("prot.txt",sep="\t",na.string="",header = T,row.names= 1))
met_data1 <- as.matrix(read.table("met.txt",sep="\t",na.string="",header = T, row.names= 1))
met_data2 <- as.matrix(read.table("met2_POS.txt",sep="\t",na.string="",header = T, row.names= 1))
met_data3 <- as.matrix(read.table("met2_NEG.txt",sep="\t",na.string="",header = T, row.names= 1))
# check that the last column is blank in all four tables before removing it
n <- ncol(pro_data)
pro_data <- pro_data[,-n]
met_data1 <- met_data1[,-n]
met_data2 <- met_data2[,-n]
met_data3 <- met_data3[,-n]

# write a function for TIC normalization
TICnorm <- function(x) {
  TIC_sum <- apply(x,2,sum)
  met_com <- rbind(x,TIC_sum)
  TIC_met <- met_com /matrix(met_com["TIC_sum", ], nrow = nrow(met_com), ncol = ncol(met_com), byrow = TRUE)
  n <- nrow(met_com)
  return(TIC_met[-n,])
}
met1 <- TICnorm(met_data1)
met2 <- TICnorm(met_data2)
met3 <- TICnorm(met_data3)
# combine metabolomics data
all_met <- rbind(met1,met2,met3)

# create MOFA object
pro_met <- list(all_met,pro_data)
MOFAobject <- create_mofa(pro_met)

# set the view names
views_names(MOFAobject) <- c("metabolomics","proteomics")

# visualise the structure of the data
plot_data_overview(MOFAobject)

# define MOFA options
# define data options
data_opts <- get_default_data_options(MOFAobject)
head(data_opts)
# define model options
model_opts <- get_default_model_options(MOFAobject)
head(model_opts)
# define training options
train_opts <- get_default_training_options(MOFAobject)
head(train_opts)
# build and train the MOFA object
# prepare the MOFA object
MOFAobject <- prepare_mofa(
  object = MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)
# train the MOFA model
outfile = file.path(getwd(),"model.hdf5")
MOFAobject.trained <- run_mofa(MOFAobject, outfile, use_basilisk = TRUE)
```

### 3.2 Downstream analysis in R

```r
# load model
model <- load_model("model.hdf5")
# add metadata to the model
meta_data<- read.table("metadata.txt",sep="\t",head=T)
samples_metadata(model) <- meta_data
head(model@samples_metadata, n=3)
# sample Place  group
# 1 U_Connect_1.2     U group1
# 2  U_Solist_1.2     U group1
# 3  U_Bintje_1.1     U group1


# plot total variance explained per view
# How much of the variation in each dataset do all the factors explain together?
plot_variance_explained(model, x="view", y="factor", plot_total = T)[[2]]

# variance decomposition by Factor
# How much of the variation in each dataset does each factor explain?
plot_variance_explained(model, x="view", y="factor", plot_total = T)[[1]]


# visualisation of factors
# check the correlation between factors
# Check if some factors are strongly correlated.
plot_factor_cor(model)

# plot factor values
# Each sample has a score for each factor. Here I use different colors for the two sites.
plot_factor(model,
                 factors =c(1,2,3,4,5),
                  color_by = "Place",
                 dot_size = 2,   # change dot size
                 dodge = T,      # dodge points with different colors
                 legend = T,          # show the legend
                 add_violin = T,      # add violin plots,
                 violin_alpha = 0.25  # transparency of violin plots
)


# visualization of feature weights of different factors in different views
# The larger the absolute weight, the more strongly the feature is related to the factor.
# plot the top features and show the sign of each weight
plot_top_weights(model,
                 view = "metabolomics", # view of interest
                 factor = 1, # factor of interest
                 nfeatures = 15  # number of features
)


# Visualisation of patterns in the input data
# Use a heatmap to check how the top proteins vary across samples.
# Here I select 20 proteins based on their weights for factor 1 and cluster both rows and columns.
plot_data_heatmap(model,
                  view = "proteomics", # view of interest
                  factor =1,  # factor of interest
                  denoise = T,
                  features = 20, # number of features
                  cluster_rows = TRUE, cluster_cols = T,
                  show_rownames = TRUE, show_colnames = T,
                  scale = "row"
)
```

### 3.3 Gene set enrichment analysis in MOFA
Use the binary matrix prepared in Step 2.

```r
# load model
model <- load_model("model.hdf5")

# read the binary matrix for GO terms
go_matrix <- as.matrix(read.table("go_matrix.txt",sep="\t",na.string="",header = T,row.names= 1))

# check that the last column is blank before removing it
n<- ncol(go_matrix)
go_matrix <- go_matrix[,-n]

# read the binary matrix for EC numbers
ec_matrix <- as.matrix(read.table("ec_matrix.txt",sep="\t",na.string="",header = T,row.names= 1))

# run the enrichment analysis using GO terms and positive weights as an example
enrichment.parametric <- run_enrichment(model,
                                        view = "proteomics",  # view of interest
                                        factors = 1:5, # factors of interest
                                        feature.sets = go_matrix,
                                        sign = "positive", # it's recommended to do GSEA separately for positive and negative weights
                                        statistical.test = "parametric"
)


# plot results of enrichment analysis
# plot a heatmap with gene sets in rows and factors in columns
plot_enrichment_heatmap(enrichment.parametric)

# plot the top gene sets for a specific factor
plot_enrichment(enrichment.parametric,
                factor = 1,  # factor of interest
                max.pathways = 10 # number of pathways
)
# show which proteins contribute to the enrichment of each gene set
plot_enrichment_detailed(enrichment.parametric,
                         factor = 1, # factor of interest
                         max.genes = 8,  # number of genes
                         max.pathways = 5 # number of pathways
)
```
