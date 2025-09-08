Cell Ranger aligns scRNASeq data to a reference genome and counts the number of reads aligned to genes of this reference. As this analysis used 10X white-listed barcodes, I used the `count` command. Information on obtaining the mouse genome is found in my [earlier documentation.](https://github.com/MattHuff/SingleCellDocumentation_112023/wiki/Cell-Ranger)

Cell Ranger cannot be run as a For loop, so you have to submit each run individually. You can queue multiple jobs at the same time, but it may take some time for jobs to submit this way. For this documentation, I will show the last sample run. For the sake of privacy, I am scrubbing the sample IDs. 

```
#!/bin/bash

#SBATCH --job-name 2_cellranger
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=80gb
#SBATCH --time=02:00:00
#SBATCH -p musc3

cd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/3_cellranger

apptainer exec -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/2_cellranger /project/stefanoberto/musc/singularity_images/biocm-cellranger_latest.sif cellranger count --id=run_Dchs_12 \
	--fastqs=/project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/raw_data \
	--create-bam true \
	--sample=<sample_id> \
	--transcriptome=refdata-gex-mm10-2020-A
```