[DropletQC](https://github.com/powellgenomicslab/DropletQC) calculates the nuclear fraction (NF) score for each cell bar code in a single-cell experiment. This can be used to filter out "empty" droplets with ambient RNA or droplets containing damaged cells. We will use these results to help filter out cells during the Seurat initialization steps.

This step, like Cell Ranger, is run one file at a time. The final file is shown here, with sample names scrubbed:

```
#!/bin/bash

#SBATCH --job-name=3_dropletQC_sample12
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=80gb
#SBATCH --time=04:00:00
#SBATCH -p musc3

cd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/3_dropletQC

singularity exec -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/3_dropletQC /project/stefanoberto/musc/singularity_images/misc_tools/dropletQC.sif \
	Rscript /project/stefanoberto/musc/reference/tools/NF_dropletQC.R \
	--annotation_path /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/2_cellranger/refdata-gex-mm10-2020-A/genes/genes.gtf  \
	--bam_file /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/2_cellranger/run_Dchs_12/outs/possorted_genome_bam.bam \
	--barcodes /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/2_cellranger/run_Dchs_12/outs/raw_feature_bc_matrix/barcodes.tsv.gz  \
	--sample_name <sample_id> \
	--output_path /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/3_dropletQC
```

Note: This step can be run before or after [[Cellbender]], as the outputs of DropletQC are not contingent on the outputs of Cellbender or vice versa. Please pay close attention to the order you analyzed your samples during Cell Ranger - it is important that the samples match for accurate reporting.

Once the Droplet QC files are copied, open a new terminal window and set the working directory to a known location on your computer. Within this directory, run the following command to copy the DropletQC outputs:

```
cd ~/Downloads/Dchs_scRNASeq_082025/3_dropletQC/
rsync -avzh -e ssh "<user_id>@hpcdtn01.rcd.clemson.edu:/path/to/results/DCHS_scRNASeq_081125/analysis/3_dropletQC/*.csv
```