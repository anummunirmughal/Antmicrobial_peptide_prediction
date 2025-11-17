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
# -----------------------------------------------------------
# RULE ALL
# -----------------------------------------------------------

rule all:
    input:
        expand(f"{OUTDIR}/fgenesb/{{sample}}.genes", sample=GENOMES),
        expand(f"{OUTDIR}/orfs/{{sample}}.orfs", sample=GENOMES),
        expand(f"{OUTDIR}/promoters/{{sample}}.promoters", sample=GENOMES),
        expand(f"{OUTDIR}/p2cs/{{sample}}.p2cs", sample=GENOMES),
        expand(f"{OUTDIR}/bagel4/{{sample}}.bacteriocins", sample=GENOMES),
        f"{OUTDIR}/ggdc/README_GGDC_manual_step.txt",
        f"{OUTDIR}/model/model_output.txt"

# -----------------------------------------------------------
# CREATE OUTPUT DIRECTORIES
# -----------------------------------------------------------

rule make_dirs:
    output:
        touch(f"{OUTDIR}/directories_created.txt")
    run:
        import os
        for d in ["fgenesb","orfs","promoters","p2cs","bagel4","ggdc","model","scripts"]:
            os.makedirs(f"{OUTDIR}/{d}", exist_ok=True)

