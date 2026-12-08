import pandas as pd
import numpy as np
import glob, os, warnings, argparse
warnings.filterwarnings("ignore")

import Bio.SeqUtils
import Bio.Data
from Bio import Seq, SeqIO, Entrez

# dataframe of all regions in H37Rv and their coordinates. Includes genes and non-coding regions
h37Rv_full = pd.read_csv("~/Mtb_Megapipe/references/ref_genome/Mycobacterium_tuberculosis_H37Rv_txt_v5.txt", sep='\t')

################################################################## NOTES ##################################################################

parser = argparse.ArgumentParser()

# Add a required string argument for the input file (annotations)
parser.add_argument("-i", "--input", dest='input_file', type=str, required=True)
parser.add_argument("-o", "--output", dest='output_file_basename', type=str, required=True)
parser.add_argument("-v", "--version", dest='catalog_version', type=int, required=False, default=3, help='Which version of the WHO catalog to use (2 or 3 only)')
parser.add_argument('--AF-thresh', type=float, dest='AF_thresh', default=0.75, help='Alternative allele frequency threshold (exclusive) to consider variants present. Default = 0.75')

cmd_line_args = parser.parse_args()

input_file = cmd_line_args.input_file
output_file_basename = cmd_line_args.output_file_basename
catalog_version = cmd_line_args.catalog_version
AF_thresh = cmd_line_args.AF_thresh

# must be a float in the range [0, 1)
if AF_thresh > 1:
    AF_thresh /= 100


who_catalog = pd.read_csv(f"~/Mtb_Megapipe/references/WHO_catalog_resistance/V{catalog_version}/catalog_mutations.csv")


def get_all_drug_resistances(df):

    resistance_dict = {}

    # in V3 catalog, there are only compensatory mutations in ahpC. There are negating mutations for multiple drugs and genes, so that has to be done when iterating through genes
    # but compensatory mutations can just be gotten once at the beginning because it is just for ahpC
    compens_mutations = who_catalog.dropna(subset='Comment').query("Comment.str.contains('Compensatory')").variant.values

    silent_lst = ['initiator_codon_variant', 'stop_retained_variant', 'synonymous_variant']
    
    for drug in np.sort(who_catalog['drug'].unique()):

        # get only Group 1-2 resistance mutations
        R_assoc_variants = who_catalog.query("drug==@drug & confidence.str.contains('Assoc w R')").variant.values

        # for BDQ/CFZ, LoF in mmpL5 abrogates the effect of R-assoc Rv0678 mutations
        # for AMK/KAN, LoF in eis abrogates the effect of R-assoc eis promoter mutations
        # checked that the only mutations with "Abrogates" in the comments are these mutations
        negating_muts = who_catalog.dropna(subset="Comment").query("drug==@drug & Comment.str.contains('Abrogates') & variant in @df.variant.values").variant.values

        # but for AMK and KAN, they could still have non-eis resistance variants. And for Bedaquiline, it could still have atpE resistance variants
        # so make sure to negate only resistance-associated variants in those genes
        negated_genes = who_catalog.dropna(subset="Comment").query("drug==@drug").query("Comment.str.contains('Can only confer resistance if genetically linked to a functional')").gene.unique()

        # so remove the variants whose effects would be negated
        if len(negating_muts) > 0:
            R_assoc_variants = [variant for variant in R_assoc_variants if variant.split('_')[0] not in negated_genes]

        if len(df.query("variant in @R_assoc_variants")) > 0:
            resistance_dict[drug] = 'R'
        else:
            resistance_dict[drug] = 'S'

        # check for isoniazid compensatory mutations
        if drug == 'Isoniazid' and resistance_dict[drug] == 'S':
            
            # check if there are ahpC compensatory mutations
            if len(df.query("variant in @compens_mutations")) > 0:
            
                # then check that there is also a Group 3 katG variant
                # If so, then the combination of the compensatory mutation and a Group 3 non-silent katG variant indicates resistance
                if len(df.loc[(df['GENE']=='katG') & (df['WHO_confidence']=='3) Uncertain significance') & (~df['EFFECT'].str.contains('|'.join(silent_lst)))]) > 0:
                    resistance_dict[drug] = 'R'
    
    resistance_df = pd.DataFrame(resistance_dict, index=[0]).T.reset_index()
    resistance_df.columns = ['Drug', 'Phenotype']
    return resistance_df

    

def make_susceptible_dataframe():
    '''
    Make a dataframe with S for all 15 drugs
    '''
    
    resistance_df = pd.DataFrame(columns=['Drug', 'Phenotype'])
    resistance_df['Drug'] = np.sort(who_catalog['drug'].unique())
    resistance_df['Phenotype'] = 'S'

    return resistance_df




# add a suffix for the AF threshold
output_file = output_file_basename + f"_AF_thresh_{int(AF_thresh*100)}.csv"
    
# if os.path.isfile(output_file):
#     exit()

if 'annot' not in input_file:
    input_file = input_file.replace('.tsv', '_annot.tsv')

# read in processed variants file
df = pd.read_csv(input_file, sep='\t')

# the variants_annot.tsv file is created for snakemake compatibility reasons, but it may be empty, indicating that there are no non-IMPRECISE variants in the WHO catalog regions
if len(df) == 0:
    print(f"{input_file} is all drug-susceptible")
    resistance_df = make_susceptible_dataframe()
    resistance_df.to_csv(output_file, index=False)
    exit()

# for VCFs that weren't generated in the typical way. These were generated by pairwise aligning an assembly and H37Rv, then calling variants. So many of the QC columns aren't there
if sum(pd.isnull(df['FILTER'])) == len(df):
    ignore_QC = True
else:
    ignore_QC = False

# print(f"ignore_QC: {ignore_QC}")
    
# some issues with indels: indels with AF in the range (0.25, 0.75] are often present at a high level, but reads that start or end near the indel position don't cover it sufficiently and won't be considered as supporting the indel. These will pull down the AF, even though the indel is present in many reads. So set the AF thresold at 0.25 for these and additionally check that at least 5 reads support the indel (IC or DC).
# these variants typically have high MQ and DP, so they are very likely real. Seems to be a sequencing artifact / issue
# this is quite prevalent in ethA and to a lesser degree, other non-essential drug resistance genes like katG, pncA, Rv0678, mmpL5, and mmpS5
# set AF = 0.25 for long indels (difference > 10). For short indels, use AF = 0.75 as usual
if not ignore_QC:
    # check that the complement of what you want is not true because not all variant types have all fields filled in, so you will lose some if you do i.e. AF > 0.75
    # for indels (including gene deletions), only check DP, AF, MQ, and FILTER because BQ and QUAL are often NaN for them
    df_highConf_muts = pd.concat([# long deletions
                                    df.loc[(df['REF'].str.len() - df['ALT'].str.len() > 10) & 
                                           (~df['FILTER'].str.contains('|'.join(['Del', 'LowCov'])))
                                            ].query("~(AF <= 0.25) & ~(DP < 5) & ~(MQ < 30) & ~(DC < 5)"), # deletion
        
                                    # long insertions
                                    df.loc[(df['ALT'].str.len() - df['REF'].str.len() > 10) & 
                                           (~df['FILTER'].str.contains('|'.join(['Del', 'LowCov'])))
                                            ].query("~(AF <= 0.25) & ~(DP < 5) & ~(MQ < 30) & ~(IC < 5)"), # insertion
    
                                    # short deletions: 
                                    df.loc[(df['REF'].str.len() - df['ALT'].str.len() <= 10) &
                                           (df['REF'].str.len() - df['ALT'].str.len() > 0) &
                                           (~df['FILTER'].str.contains('|'.join(['Del', 'LowCov'])))
                                            ].query("~(AF <= @AF_thresh) & ~(DP < 5) & ~(MQ < 30) & ~(DC < 5)"), # deletion
                                  
                                    # short insertions: 
                                    df.loc[(df['ALT'].str.len() - df['REF'].str.len() <= 10) &
                                           (df['ALT'].str.len() - df['REF'].str.len() > 0) &
                                           (~df['FILTER'].str.contains('|'.join(['Del', 'LowCov'])))
                                            ].query("~(AF <= @AF_thresh) & ~(DP < 5) & ~(MQ < 30) & ~(IC < 5)"), # insertion
    
                                    # for SNPs/MNPs, check everything
                                    df.loc[(df['REF'].str.len() == df['ALT'].str.len()) & 
                                           (~df['FILTER'].str.contains('|'.join(['Del', 'LowCov'])))
                                            ].query("~(QUAL < 10) & ~(AF <= @AF_thresh) & ~(DP < 5) & ~(BQ < 20) & ~(MQ < 30)") # SNP
                                 ])
else:
    # use all variants, don't do any QC filtering
    df_highConf_muts = df.copy()

resistance_df = get_all_drug_resistances(df_highConf_muts)
resistance_df.to_csv(output_file, index=False)