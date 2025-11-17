###############################################
# Snakemake Pipeline for Bacteriocin Discovery
# FULL PIPELINE – ONE FILE
###############################################

# -----------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------

SOFTWARE = "/home/anum/software"
DATASET  = "/home/anum/microbial_genome_analysis/dataset"
OUTDIR   = "/home/anum/microbial_genome_analysis"
MATLAB_SCRIPT = f"{OUTDIR}/scripts/bacteriocin_model.m"

GENOMES = [
    "Propionibacterium_acnes",
    "Staphylococcus_epidermidis",
    "Corynebacterium_simulans",
    "Staphylococcus_capitis",
    "Staphylococcus_hominis",
    "Corynebacterium_kroppenstedtii",
    "Corynebacterium_tuberculostearicum",
    "Corynebacterium_aurimucosum",
    "Corynebacterium_amycolatum",
    "Streptococcus_mitis"
]
