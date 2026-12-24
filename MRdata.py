import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import warnings
import psutil
import argparse
import concurrent.futures
warnings.filterwarnings('ignore')


def Rsquared(minor_allelefreq, beta):
    return 2*minor_allelefreq*(1-minor_allelefreq)*beta**2

def Fstat(rsquared, n):
    return rsquared*(n - 2)/(1 - rsquared)


def get_data(GWAS_dir, sep, sorting_key=None):

    """
    Collect full GWAS summary statistics for exposures of interest.

    Args:
        GWAS_dir (str): Directory containing GWAS subdirectories and files for
                        exposures of interest.
    
        sep (str): Delimiter used in individual GWAS files.

        sorting_key (function): Optional function to extract a desired comparison
                                key for sorting of exposure names/subdirectories

    Returns:
        List of dataframes for each exposure with full GWAS statistics.
    """

    
    exposure_list = sorted(glob.glob(os.path.join(GWAS_dir, '*')), key = sorting_key)
    
    exposure_chrom = []

    for i in exposure_list:
        files_list = glob.glob(os.path.join(i, '*'))
        exposure_chrom.append(files_list)

    full_gwas = []
    for i in range(len(exposure_chrom)):
    #for i in range(10):
        full_genome_gwas = pd.concat([pd.read_table(f, delimiter = sep) for f in exposure_chrom[i]], ignore_index = True)
        full_gwas.append(full_genome_gwas)

    return full_gwas


def select_sig_variants(GWAS_dir, output_dir, gwas_list, pval, POS, sig_threshold=5e-8, variant_type='cis', CHROM=None, genomic_coordinates=None, window=None, sorting_key=None):
    """
    Select significant variants for exposures of interest.

    Args:
        GWAS_dir (str): Directory containing GWAS subdirectories and files for
                        exposures of interest.

        output_dir (str): Directory to which to send output files.
    
        gwas_list: List containing GWAS statistics for exposures
    
        pval (str): Label used in GWAS statistics files to denote the p-value column

        POS (str): Label used in GWAS statistics files to denote the genomic position column.
    
        sig_threshold (float): p-value significance threshold
    
        variant_type (str): Type of the variants to analyze. Options are 'cis'
                            for cis-acting or 'cis+trans' for searching across genome.
    
        CHROM (str): Label used in GWAS statistics files to denote the chromosome column.
    
        genomic_coordinates : List of tuples with chromosome number and gene start and
                              stop coordinates for cis-variant analysis
    
        window: Amount (in bp) beyond genomic coordinates within which to search for
                cis-variants (e.g. 300000 will look for variants within 300000 bp of gene)

        sorting_key (function): Optional function to extract a desired comparison
                                key for sorting of exposure names/subdirectories

    Output:
        csv files for each exposure containing summary statistics for significant variants.
    """

    exposure_list = sorted(glob.glob(os.path.join(GWAS_dir, '*')), key = sorting_key)
    exposure_names = [os.path.basename(os.path.normpath(p)) for p in exposure_list]
    assert len(exposure_names) == len(genomic_coordinates), (f"Length mismatch: {len(exposure_names)} exposures vs {len(genomic_coordinates)} coordinates")
    
    coord_map = {exp: {"chr": c, "start": s, "end": e} for exp, (c, s, e) in zip(exposure_names, genomic_coordinates, strict=True)}
    gwas_map = {exp: {"gwas_dat": g} for exp, g in zip(exposure_names, gwas_list, strict=True)}

    # Verify every target exposure has a valid, non-empty coordinate entry
    missing_or_empty = [exp for exp in exposure_names if exp not in coord_map or coord_map[exp] is None]

`   if missing_or_empty:
        raise KeyError(f"Missing coordinates for {len(missing_or_empty)} exposures:" f" {missing_or_empty}")

    print(f"Successfully mapped and validated {len(coord_map)} exposures.")

    
    for exp in exposure_names:
        if variant_type == 'cis':
            try:
                gwas = gwas_map[exp]["gwas_dat"]
                region = coord_map[exp]
                chromosome = region["chr"]
                lower_limit_pos = max(0, region["start"] - window)
                upper_limit_pos = region["end"] + cis_window
                gwas_cis_bychrom = gwas[gwas[CHROM] == chromosome]
                gwas_cis = gwas_cis_bychrom[(gwas_cis_bychrom[POS] > lower_limit_pos) & (gwas_cis_bychrom[POS] < upper_limit_pos)]
                gwas_cis = gwas_cis.sort_values(POS)
                gwas_genomesignificant = gwas_cis[gwas_cis[pval] < sig_threshold]

                gwas_genomesignificant.loc[gwas_genomesignificant.A1FREQ > 0.5, 'MAF'] = 1 - gwas_genomesignificant['A1FREQ']
                gwas_genomesignificant.loc[gwas_genomesignificant.A1FREQ < 0.5, 'MAF'] = gwas_genomesignificant['A1FREQ']

                gwas_genomesignificant['R^2'] = gwas_genomesignificant.apply(lambda x: Rsquared(x['MAF'], x['BETA']), axis=1)
                gwas_genomesignificant['F-statistic'] = gwas_genomesignificant.apply(lambda x: Fstat(x['R^2'], x['N']), axis=1)

                gwas_genomesignificant = gwas_genomesignificant[gwas_genomesignificant['F-statistic'] > 10]
                
                if not gwas_genomesignificant.empty:
                    gwas_genomesignificant.to_csv(f'{output_dir}/{exp}_full_sig_variants.csv')
                elif gwas_genomesignificant.empty:
                    print(f"Dataframe for {exp} is empty, not writing to file.")
            except Exception as e:
                print(f"Error processing {exp}: {e}")
                continue
        elif variant_type == 'cis+trans':
            gwas = gwas_map[exp]["gwas_dat"]
            gwas_genomesignificant = gwas[gwas[pval] < sig_threshold]
            if not gwas_genomesignificant.empty:
                gwas_genomesignificant.to_csv(f'{output_dir}/{exp}_full_sig_variants.csv')
            elif gwas_genomesignificant.empty:
                print(f"Dataframe for {exp} is empty, not writing to file.")
                
