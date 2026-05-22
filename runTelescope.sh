#!/bin/bash
#SBATCH --time=0-12:00:00
#SBATCH --cpus-per-task=2
#SBATCH --array=9
#SBATCH --mem-per-cpu=64G

TMPDIR=/scratch/jsemple/tmp_tele_$SLURM_ARRAY_TASK_ID
mkdir -p $TMPDIR

genomeVer=WS295
genomeDir=/mnt/external.data/MeisterLab/publicData/genomes
genomeFile=${genomeDir}/${genomeVer}/c_elegans.PRJNA13758.${genomeVer}.genomic.fa
#gene_gtfFile=${genomeDir}/${genomeVer}/c_elegans.PRJNA13758.${genomeVer}.canonical_geneset.gtf
#rpt_gtfFile=${genomeDir}/TEtranscripts_rmsk/WB_rmsk_TE.gtf
#gtfFile=${genomeDir}/dfam35/WS295_canonicalgenes_Dfam3.5nr_repeats.gtf


WORK_DIR=/mnt/external.data/MeisterLab/FischleLab_KarthikEswara/ribo0seq_telescope
CONFIG_FILE=/mnt/external.data/MeisterLab/nf-core/unibe_izb.config
#gtfFile=${WORK_DIR}/ce11_rmsk_TE.gtf.gz

gtfFile=$WORK_DIR/WS295_canonicalgenes_Dfam3.5nr_repeats.uniq_gene_id.gtf

TELESCOPE_SIF=/mnt/external.data/MeisterLab/containers/telescope_1.0.3_fix--py36h87e0c26_0.sif

SAMPLE_SHEET=$WORK_DIR/bamlist.csv

# Print the task index.
echo "My SLURM_ARRAY_TASK_ID: " $SLURM_ARRAY_TASK_ID

line_num=$((SLURM_ARRAY_TASK_ID + 1))
line=$(sed -n "${line_num}p" $SAMPLE_SHEET)

IFS=',' read -r -a sample_data <<< "$line"
sample_name=${sample_data[0]}
bamFile=${sample_data[1]}

mkdir -p $WORK_DIR/bam
filename=`basename $bamFile`
namesorted="${filename/.sorted.bam/.nsorted.bam}"
if [ ! -f "$WORK_DIR/bam/$namesorted" ]; then
  echo "name sorting " $filename
  samtools collate -o $WORK_DIR/bam/$namesorted -T $TMPDIR/$filename --output-fmt BAM -@  $SLURM_CPUS_PER_TASK $bamFile
fi

mkdir -p $WORK_DIR/telescope/$sample_name
echo "running telescope for " $namesorted
# need --cleanenv to use container R rather than system R
singularity exec --cleanenv --bind ${genomeDir} $TELESCOPE_SIF telescope assign $WORK_DIR/bam/$namesorted  $gtfFile --outdir $WORK_DIR/telescope/$sample_name --exp_tag $sample_name --tempdir $TMPDIR --attribute gene_id --updated_sam

echo "telescope run finished" && date

rm -rf $TMPDIR
echo "tmpdir cleanup finished" && date
