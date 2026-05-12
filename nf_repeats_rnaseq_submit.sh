#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --mem-per-cpu=4G
#SBATCH --ntasks=1


source $CONDA_ACTIVATE env_nf

# percentages
export NXF_JVM_ARGS="-XX:InitialRAMPercentage=25 -XX:MaxRAMPercentage=75"

genomeVer=WS295
genomeDir=/mnt/external.data/MeisterLab/publicData/genomes/${genomeVer}
genomeFile=${genomeDir}/c_elegans.PRJNA13758.${genomeVer}.genomic.fa
#gtfFile=${genomeDir}/c_elegans.PRJNA13758.${genomeVer}.canonical_geneset.gtf
gtfFile=${genomeDir}/../dfam35/WS295_canonicalgenes_Dfam3.5nr_repeats.gtf


WORK_DIR=/mnt/external.data/MeisterLab/FischleLab_KarthikEswara/ribo0seq_telescope
CONFIG_FILE=/mnt/external.data/MeisterLab/nf-core/unibe_izb.config
#gtfFile=${WORK_DIR}/ce11_rmsk_TE.gtf.gz

# for mapping repeats:
#starArgs='--outFilterMultimapNmax 6000 --winAnchorMultimapNmax 6000 --outMultimapperOrder Random --outSAMmultNmax 1 --outSAMprimaryFlag OneBestScore --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.08 --outFilterScoreMinOverLread 0.3  --outFilterMatchNminOverLread 0.3'

#salmonArgs='--seqBias --gcBias'
# consider adding '--softclipOverhangs --numBootstraps 30' 

nextflow run nf-core/rnaseq -profile singularity -r 3.22.2 --input ${WORK_DIR}/samplesheet.csv --multiqc_title multiqc_rnaseq --outdir $WORK_DIR -c $CONFIG_FILE --fasta $genomeFile --gtf $gtfFile --extra_star_align_args '--outFilterMultimapNmax 100 --winAnchorMultimapNmax 100 --alignIntronMax 100000 --outFilterMismatchNoverLmax 0.04' 

# this script was not run, but the star suggestions would be the ones above, slightly more detail than TEtranscripts which is what i used in my analysis
# Mapping recommendations from Schwarz, Robert, Philipp Koch, Jeanne Wilbrandt, and Steve Hoffmann. 2022. “Locus-Specific Expression Analysis of Transposable Elements.” Briefings in Bioinformatics 23 (1): bbab417.

