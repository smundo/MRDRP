# MRDRP: A Mendelian Randomization-based Drug Repurposing Pipeline with AI-facilitated prioritization

MRDRP is a Python-based framework for performing Mendelian Randomization (MR) in the context of drug repurposing. It uses summary statistics data to perform two-sample MR analyses between exposures of interest and a relevant outcome. The pipeline's main function is to iterate through individual "exposure-outcome" relationships and obtains causal estimates between each exposure and the outcome of interest by using the R package [TwoSampleMR](https://mrcieu.github.io/TwoSampleMR/) [[1]](#1). Upon identifying proteins with significant MR estimates, additional scripts allow the user to input a list of drug-gene interactions and query large-language models to prioritize drug candidates for repurposing as potential treatment for a disease of interest [[2]](#2).

MRDRP consists of two primary Python files for data retrieval and MR analysis execution: MRdata.py and MRanalysis.py, respectively. Each file contains functions that the user will access to perform MR. Below is a quick outline of the main functions included for primary MR analysis (see Usage for a full example):

### MRdata.py

At the moment, usage of MRdata.py requires that the user have their exposure summary data organized in the following directory structure:

<img width="621" alt="directoriesMRDRP" src="https://github.com/user-attachments/assets/27c18521-096a-4ac7-bdcd-b384ceae4a6e" />

#### Functions:
* `get_data()` : 
    * retrieves data from main exposure directory

    * returns a list of pandas dataframes for each exposure with summary statistics.

* `select_sig_variants()` :
    * selects significant variants for each exposure, based on a user-defined significance threshold. The user has the option to select either cis-acting or cis+trans-acting variants.

    * Cis-variant analysis is the function default. It is assumed that the user has already collected the chromosomes and genomic positions of the genes of interest; these can be used as an argument in this function (see below example).

    * returns csv files for each exposure containing summary statistics for significant variants

### MRanalysis.py

#### Functions:
* `LD_clump()` :
    * Performs LD clumping on the significant variants of each exposure. Option to do local clumping, or perform clumping by connecting to the remote server used by TwoSampleMR. Default is local clumping.
        * Local clumping requires the user to point to a reference genome file

    * Returns:
         * List of exposure instrumental variables (IVs) for each exposure, as R dataframes
         * List of exposure names for use in the next function (for file-labeling purposes).
         

* `MR_analysis()` :
    * performs MR analysis on clumped variants

    * returns 6 different lists:
        * 4 lists of pandas dataframes for each exposure containing: MR results, harmonized data, pleiotropy tests, heterogeneity tests
        * 2 lists of plots (R objects): MR scatter plots, single-SNP plots

        * Also outputs these products (dataframes + plots) to desired destination directories


## Basic requirements

MRDRP requires the latest versions of Python and R. When using a large amount of data, it is recommended to run the pipeline using more advanced computational resources, such as those offered by supercomputing clusters.

For installation of the TwoSampleMR package and ieugwasr, perform the following in an R session:

```R
install.packages("remotes")
library(remotes)
install_github("MRCIEU/TwoSampleMR")

install.packages("ieugwasr", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
```

For local LD clumping of variants (i.e., not using the OpenGWAS API/server), a LD reference panel and PLINK binaries are required. In our study, we use the official MRC IEU 1000 Genomes reference panel, which can be downloaded [here](https://cran.r-project.org/web/packages/ieugwasr/vignettes/local_ld.html) to your directory of choice. To get the PLINK binaries, perform the following command in an R session:

```R
remotes::install_github("MRCIEU/genetics.binaRies")
```

## Data requirements

MRDRP requires GWAS summary statistics files as the initial input. It is meant to be generalized such that the user may use whichever datasets they wish, so long as they include the following minimum information for MR analysis[[1]](#1):

* rsID of each SNP
* effect size
* standard error of the effect size
* effect allele

We also list the summary statistics specific to the pipeline's pilot study [[2]](#2), as well as how to access them:

* UK Biobank Pharma Proteomics Project (UKB-PPP; discovery dataset): https://www.synapse.org/Synapse:syn51364943/wiki/622119
* ARIC study (replication dataset): http://nilanjanchatterjeelab.org/pwas
* GLGC: https://csg.sph.umich.edu/willer/public/glgc-lipids2021/
* Coronary artery disease GWAS meta-analysis: https://www.ebi.ac.uk/gwas/studies/GCST90132314



## Usage

Below are some basic examples of how to use the pipeline, assuming 4 exposures of interest (documentation on each function can be accessed via e.g. `print(MRdata.function.__doc__)` and `print(MRanalysis.function.__doc__)`).

Note: arguments should be changed accordingly based on the user's study

### Data retrieval

```python
import MRdata

### Collect exposure data ###

gwas_all = MRdata.get_data('/path/to/exposures_directory', sep='your_delimiter')

### Previously acquired genomic positions for 4 genes of interest ###

positions_build37 = [(16, 67516474, 67517716), (15, 90328120, 90358633), (14, 20923350, 20925927), (19, 36358801, 36370693)]

### Select significant variants near above positions, expanded by a window of 300 kbp ###

MRdata.select_sig_variants('/path/to/exposures_directory', output_dir='/path/to/output_directory', gwas_list=gwas_all, pval='p-value', POS='POS19', CHROM='CHROM', genomic_coordinates=positions_build37, window=300000)
```

### MR analysis

```python
import MRanalysis

### Perform LD clumping (uses output directory specified in previous step as input) ###

exposure_variants, exposure_names = MRanalysis.LD_clump(siv_var_dir='/path/to/output_directory', rsid='rsid', beta='BETA', se='SE', effect_allele='ALLELE1', other_allele='ALLELE0', eaf='A1FREQ', pval='p-value', ref_genome_file='/path/to/ref_genomefile', samplesize='N', chrom='CHROM', pos='POS19', local_clump=True)

### Perform MR analysis ###

mrresults, mrdat, pleiotropy, heterogeneity, plots, plots_singleSNP = MRanalysis.MR_analysis(exposure_variants, exposure_names, '/path/to/outcome_GWAS', delimiter='\t', rsid_outcome='rsID', beta_outcome='EFFECT_SIZE', se_outcome='SE', effect_allele_outcome='ALT', other_allele_outcome='REF', eaf_outcome='POOLED_ALT_AF', pval_outcome='pvalue', res_out='/MRresults/destination', data_out='/harmonized_data/destination', pleiotropy_out='/pleiotropy_tests/destination', het_out='/heterogeneity_tests/destination', plot_out='/MR_scatterplots/destination', singleSNP_out='/singleSNP_plots/destination')


### User's code here to manipulate previous output, select results for exposures with significant MR estimates, etc. ###

```

## References
<a id="1">[1]</a> 
Hemani G, Zheng J, Elsworth B, Wade KH, Baird D, Haberland V, Laurin C, Burgess S, Bowden J, Langdon R, Tan VY, Yarmolinsky J, Shihab HA, Timpson NJ, Evans DM, Relton C, Martin RM, Davey Smith G, Gaunt TR, Haycock PC, The MR-Base Collaboration.
The MR-Base platform supports systematic causal inference across the human phenome.
eLife 2018;7:e34408. doi: 10.7554/eLife.34408

<a id="2">[2]</a>
Mundo S, Grabowska ME, Dickson AL, Xin Y, Babanejad M, Serley S, Chen AJ, Li B, Li L, Stein CM, Wei W, Feng Q. A
Mendelian randomization-based drug repurposing pipeline with integrated AI-facilitated prioritization: application to lipid
traits and coronary artery disease. Version: 3. medRxiv [Preprint]. 2026 August 15. Available from:
https://www.medrxiv.org/content/10.64898/2026.02.28.26347341v3.article-info DOI: 10.64898/2026.02.28.26347341
