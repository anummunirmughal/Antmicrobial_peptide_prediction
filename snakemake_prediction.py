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

# -----------------------------------------------------------
# WRITE MATLAB MODEL SCRIPT AUTOMATICALLY
# -----------------------------------------------------------

rule write_matlab_script:
    output:
        f"{OUTDIR}/scripts/bacteriocin_model.m"
    run:
        script = r'''
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MATLAB ODE SYSTEM FOR BACTERIOCIN MODEL
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp("Running bacteriocin ODE simulation...");

Ke      = 100;
Kdeg    = 0.0;
Kdeath  = 0.179;
Krs     = 0.0;
Kgrowth = 1.39;

Bmax    = 4.15e-8;
Effect  = 1.0;

y0 = [0.1, 0.01, 0.0, 0.0];   % Resting, Growing, Central, Biophase
tspan = [0 48];

function dydt = ode_system(t, y)
    Resting  = y(1);
    Growing  = y(2);
    Central  = y(3);
    Biophase = y(4);

    Bmax    = 4.15e-8;
    Krs     = 0.0;
    Kgrowth = 1.39;
    Kdeath  = 0.179;
    Kdeg    = 0.0;
    Ke      = 100;
    Effect  = 1.0;

    dResting = ((Growing + Resting)/Bmax)*Growing - Krs*Resting - Kdeath*Resting;
    dGrowing = ((Growing + Resting)/Bmax)*Growing - Krs*Resting - (Kdeath + Effect)*Growing + Kgrowth*Growing;

    if Central <= 1e-12
        dCentral = 0;
    else
        dCentral = (1/Central) * ((Kdeg * Central) - Central);
    end

    if Biophase <= 1e-12
        dBiophase = 0;
    else
        dBiophase = (1/Biophase) * ((Ke * Central) - (Ke * Biophase));
    end

    dydt = [dResting; dGrowing; dCentral; dBiophase];
end

[t, Y] = ode45(@ode_system, tspan, y0);

output_file = "/home/anum/microbial_genome_analysis/model/model_output.txt";
fid = fopen(output_file, "w");
fprintf(fid, "Bacteriocin Model Simulation\n");
fprintf(fid, "Time Resting Growing Central Biophase\n");

for i=1:length(t)
    fprintf(fid, "%.3f %.6e %.6e %.6e %.6e\n", t(i), Y(i,1), Y(i,2), Y(i,3), Y(i,4));
end

fclose(fid);
disp("Model simulation complete.");
'''
        with open(output[0], "w") as f:
            f.write(script)
# -----------------------------------------------------------
# FGenesB
# -----------------------------------------------------------

rule fgenesb:
    input:
        fasta = f"{DATASET}/{{sample}}.fasta",
        dirs  = f"{OUTDIR}/directories_created.txt"
    output:
        genes   = f"{OUTDIR}/fgenesb/{{sample}}.genes",
        operons = f"{OUTDIR}/fgenesb/{{sample}}.operons"
    shell:
        """
        {SOFTWARE}/FGENESB -i {input.fasta} -o {output.genes} --operons {output.operons}
        """

# -----------------------------------------------------------
# ORF Finder
# -----------------------------------------------------------

rule orffinder:
    input:
        fasta=f"{DATASET}/{{sample}}.fasta"
    output:
        f"{OUTDIR}/orfs/{{sample}}.orfs"
    shell:
        """
        {SOFTWARE}/orffinder -in {input.fasta} -min 75 -start ATG -out {output}
        """
# -----------------------------------------------------------
# Promoter prediction – BTSSfinder
# -----------------------------------------------------------

rule btssfinder:
    input:
        fasta=f"{DATASET}/{{sample}}.fasta"
    output:
        f"{OUTDIR}/promoters/{{sample}}.promoters"
    shell:
        """
        {SOFTWARE}/BTSSfinder -i {input.fasta} -o {output}
        """
# -----------------------------------------------------------
# P2CS – two-component system identification
# -----------------------------------------------------------

rule p2cs:
    input:
        fasta=f"{DATASET}/{{sample}}.fasta"
    output:
        f"{OUTDIR}/p2cs/{{sample}}.p2cs"
    shell:
        """
        {SOFTWARE}/p2cs_local --in {input.fasta} --out {output}
        """


# -----------------------------------------------------------
# BAGEL4 – bacteriocin detection
# -----------------------------------------------------------

rule bagel4:
    input:
        fasta = f"{DATASET}/{{sample}}.fasta"
    output:
        f"{OUTDIR}/bagel4/{{sample}}.bacteriocins"
    shell:
        """
        {SOFTWARE}/bagel4_cli --in {input.fasta} --out {output}
        """
# -----------------------------------------------------------
# GGDC MANUAL STEP (using provided URL https://ggdc.dsmz.de/distcalc2.php)
# -----------------------------------------------------------

rule ggdc_manual:
    input:
        expand(f"{DATASET}/{{sample}}.fasta", sample=GENOMES)
    output:
        zipfile = f"{OUTDIR}/ggdc/FASTA_for_GGDC.zip",
        readme  = f"{OUTDIR}/ggdc/README_GGDC_manual_step.txt"
    run:
        import zipfile, os

        os.makedirs(f"{OUTDIR}/ggdc", exist_ok=True)

        # Create ZIP of all genomes for easy upload
        with zipfile.ZipFile(output.zipfile, 'w') as z:
            for f in input:
                z.write(f, arcname=os.path.basename(f))

        # Write detailed instructions
        with open(output.readme, "w") as f:
            f.write(
"""
GGDC MANUAL STEP REQUIRED
=====================================

Please submit the FASTA files to the GGDC calculator:

   URL: https://ggdc.dsmz.de/distcalc2.php

HOW TO SUBMIT:
----------------
1. Visit the GGDC page above.
2. Upload the file:

       FASTA_for_GGDC.zip
       (automatically created by Snakemake)

   Located at:
       /home/anum/microbial_genome_analysis/ggdc/FASTA_for_GGDC.zip

3. No parameters are required — simply click SUBMIT.

4. Download the RESULTS package after GGDC finishes processing.

5. Save the downloaded results (ZIP or TXT) into:

       /home/anum/microbial_genome_analysis/ggdc/

After placing the results files in the directory above, Snakemake
will detect GGDC as complete and proceed to the next step.
"""
            )

        print("\n==========================")
        print(" GGDC Manual Step Needed ")
        print("==========================")
        print(f"Upload this file to GGDC:")
        print(f"   {output.zipfile}")
        print("Then place the downloaded GGDC results into:")
        print(f"   {OUTDIR}/ggdc/")
        print("==========================\n")

# -----------------------------------------------------------
# MATLAB MODEL (after all bacteriocin files exist)
# -----------------------------------------------------------

rule run_model:
    input:
        bagels = expand(f"{OUTDIR}/bagel4/{{sample}}.bacteriocins", sample=GENOMES),
        script = f"{OUTDIR}/scripts/bacteriocin_model.m"
    output:
        f"{OUTDIR}/model/model_output.txt"
    shell:
        """
        matlab -nodisplay -nosplash -r "run('{MATLAB_SCRIPT}'); exit"
        """