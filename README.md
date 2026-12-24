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

For local LD clumping of variants (i.e., not using the OpenGWAS API/server), a LD reference panel and a PLINK binaries package are required. In our study, we use the official MRC IEU 1000 Genomes reference panel, which can be downloaded [here](https://cran.r-project.org/web/packages/ieugwasr/vignettes/local_ld.html) to your directory of choice. To get the PLINK binaries package, perform the following command in an R session:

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

## Example usage

Below, we provide an example on how to use the framework. Due to the generalized nature of the pipeline, we note that certain arguments should be changed accordingly based on the user's data sources and directory paths.

To create the directory structure described above, run the below command in a Unix-based terminal. The user will be prompted to enter the number of desired directories (dependent upon the number of exposures being analyzed), and upon completion will have directories that they can populate with their data.

```bash
python create_directory_structure.py
```
If the user chooses to use data from the UKB-PPP, the above script is not needed, as synapseclient commands automatically place the .tar files for the exposure/protein directories in the user’s desired directory. UKB-PPP summary statistics are publicly available, but they require a free account and a brief data-use agreement before downloading. The following are some steps for retrieval of UKB-PPP data:

### UKB-PPP Data Download

#### Request access on Synapse
1. Create a free account on [Synapse](https://www.synapse.org).
2. Navigate to the UKB-PPP Project Page (syn51364943)
3. Click "Request Access" and accept terms of use.
4. Generate a Personal Access Token (PAT) in your synapse account settings for programmatic downloads.

#### Download the Data
The full dataset is several terabytes; it is recommended to download only the specific ancestry folder or .tar protein archives needed for analysis. The rest of the example will continue with UKB-PPP data downloaded for APOE and TNF. Perform the following commands to get European Ancestry summary statistics for these proteins:

```bash
pip install synapseclient
export SYNAPSE_AUTH_TOKEN="your_personal_access_token"
synapse get syn52362532 --downloadLocation ./UKB_PPP_Proteins && synapse get syn51469040 --downloadLocation ./UKB_PPP_Proteins
```
This will store .tar protein archives in the "UKB_PPP_Proteins" parent directory. The user should then extract the .tar files, which will create the exposure subdirectories.

To map the variants to their rsIDs, the user will also need to retrieve the SNP rsID map files:

```bash
synapse get -r syn51396727 --downloadLocation ./olink_maps
``` 

### Selection of variants

The next step involves the selection of statistically significant variants for downstream MR analysis. Coordinates used in the example are those for APOE and TNF from the GRCh38 genome build, acquired from Ensembl. This step can be achieved by entering the below in a Python/IPython session or collecting them in a script, editing arguments according to the user's choices as necessary.

```python
import MRdata
from pathlib import Path

### Collect exposure data ###

gwas_all = MRdata.get_data('/path/to/UKB_PPP_Proteins', sep=' ')

### Map variants to rsIDs and transform LOG10P to p-value ###

olink_directory = '/path/to/olink_maps'
olink_file_pattern = '*.tsv'
olink_map_files = glob.glob(olink_directory + '/' + olink_file_pattern)
    
olink_rsid_fullgenome_map = pd.concat([pd.read_table(f, delimiter = '\t') for f in olink_map_files], ignore_index = True)

gwas_full_update = []
for i in range(len(gwas_all)):
    gwas = gwas_list[i]
    gwas['LOG10P'] = 10**(np.negative(gwas['LOG10P']))
    gwas.rename(columns={'LOG10P': 'p-value'}, inplace = True)
    merged_withrsid = pd.merge(olink_rsid_fullgenome_map, gwas, how='inner', on='ID')
    gwas_full_update.append(merged_withrsid)

### Previously acquired genomic positions for 2 genes of interest ###

positions_build38 = [(19, 44905791, 44909393), (6, 31575565, 31578336)]

### Select cis-variants significant at p=1e-5 ###
Path("output_directory").mkdir()

MRdata.select_sig_variants('/path/to/UKB_PPP_Proteins', output_dir='/path/to/output_directory', gwas_list=gwas_full_update, pval='p-value', POS='POS38', sig_threshold=1e-5, CHROM='CHROM', genomic_coordinates=positions_build38, window=300000)

```

### MR analysis

In this example, we perform a MR analysis with coronary artery disease, using the European Ancestry GWAS with the accession code above (https://www.ebi.ac.uk/gwas/studies/GCST90132314) from Aragam et al. 2022 (see [[2]](#2) for full reference and details). ref_genome_file should point to directory where the user has downloaded the LD reference dataset, and specifically to "EUR" for this example. These steps result in the storage of the analysis results in 6 directories (see below). Primary MR analysis results (i.e., where the user can find the MR estimates) will be under "MR_results".

Download the outcome CAD GWAS

```bash
wget https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz
```

In a Python/IPython session (or collected as a script), run the following:

```python
import MRanalysis
from pathlib import Path

### Perform LD clumping (uses output directory specified in previous step as input) ###

exposure_variants, exposure_names = MRanalysis.LD_clump(sig_var_dir='/path/to/output_directory', rsid='rsid', beta='BETA', se='SE', effect_allele='ALLELE1', other_allele='ALLELE0', eaf='A1FREQ', pval='p-value', ref_genome_file='/path/to/reference/EUR', samplesize='N', chrom='CHROM', pos='POS38', local_clump=True)

### Create destination directories for results ###

destination_folders = ["MR_results", "MR_dat", "MR_pleiotropy_results", "MR_het_results", "MR_scatter", "MR_singleSNP"]

for folder in destination_folders:
    Path(folder).mkdir(parents=True, exist_ok=True)

### Perform MR analysis ###

mrresults, mrdat, pleiotropy, heterogeneity, plots, plots_singleSNP = MRanalysis.MR_analysis(exposure_variants, exposure_names, '/path/to/GCST90132314.h.tsv.gz', delimiter='\t', rsid_outcome='rsid', beta_outcome='beta', se_outcome='standard_error', effect_allele_outcome='effect_allele', other_allele_outcome='other_allele', eaf_outcome='effect_allele_frequency', pval_outcome='p_value', res_out='/path/to/MR_results', data_out='/path/to/MR_dat', pleiotropy_out='/path/to/MR_pleiotropy_results', het_out='/path/to/MR_het_results', plot_out='/path/to/MR_scatter', singleSNP_out='/path/to/MR_singleSNP')

```

### Drug-gene interactions and AI-facilitated prioritization of drug candidates
Drug-gene interactions for protein targets identified as having significant MR estimates (in this example, at p < 0.05/2) can be retrieved by using drug databases such as DGIdb and its [API tool](https://dgidb.org/api) as well as Python wrapper equivalents such as [dgipy](https://github.com/dgidb/dgipy). Once the user has acquired a list of drugs targeting the significant proteins, they can use our AI_Prioritization_for_Drug notebook as a reference to query the three LLMs denoted in the file and rank the drugs. For this example, the user can run the notebook as is, and it will produce three files:

* CAD_drug_candidates_gpt5.5.csv
* CAD_drug_candidates_Gemini3.csv
* CAD_drug_candidates_Claude.csv

As a way to aggregate the LLM results and present drug repurposing candidates that were consistently ranked highly across the three models, the user can run drug_list_cutoff.py. This code provides a function that takes the above files as inputs and outputs the top ranked drugs at a defined threshold (e.g., top 30% ranked drugs) for each model, as well as the intersection of those lists at the threshold. Below is an example for the top 30% ranked drugs.

```python
import drug_list_cutoff.py as cutoff

cutoff.intersect(['CAD_drug_candidates_gpt5.5.csv', 'CAD_drug_candidates_Gemini3.csv', 'CAD_drug_candidates_Claude.csv'], 0.3, ['GPT5.5', 'Gemini3', 'Claude'], 'Drug')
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
