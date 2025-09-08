Cellbender removes ambient RNA from the raw output of [[Cell Ranger]]. This step is, overall, similar to [previous documentation](https://github.com/MattHuff/SingleCellDocumentation_112023/wiki/Cellbender), so this will be a brief overview of the steps.

### IMPORTANT: Get Symbolic Links

The output of Cell Ranger is divided up into individual directories containing the output files themselves. The individual output files share the same name, however, which is less than ideal for long-term analysis. I approach this by creating symbolic links with new file names, as shown below:

```
ln -s ../3_cellranger/run_Dchs_12/outs/raw_feature_bc_matrix.h5 <sample_id>_raw_feature_bc_matrix.h5
```

Once all files are linked, run the following command:

```
#!/bin/bash

#SBATCH --job-name 4_cellbender
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --gpus=2
#SBATCH --mem=200gb
#SBATCH --time=20:00:00
#SBATCH -p musc3

cd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/4_cellbender

for h5 in /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/4_cellbender/*.h5
do
	BASE=$( basename $h5 | sed 's/_raw_feature_bc_matrix.h5//g' )

	singularity exec --nv -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/4_cellbender /project/stefanoberto/musc/singularity_images/biocm-cellbender_1.0.3.sif cellbender remove-background \
		--cuda \
		--input $h5 \
		--output ${BASE}_cellbender_feature_bc_matrix.h5 \
		--fpr 0.01 \
		--epochs 150
done
```

## PTRepack

Before you copy the Cellbender output, there is one more step to complete. The most recent versions of Seurat are incompatible with the h5 format used by Cellbender. This can be fixed by running a script called `ptrepack`, available in the `pytables` Python package. Use the following code to run this command, but you must run this within an interactive session to access Singularity:

```
salloc -p musc3 --walltime=01:00:00
for h in *_filtered.h5
do
	BASE=$( basename $h | sed 's/.h5//g')
	echo "h5 $h"
	echo "BASE $BASE"
	
	singularity exec -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd  /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/4_cellbender /project/stefanoberto/musc/singularity_images/biocm-cellbender_1.0.3.sif ptrepack \
		--complevel 5 \
		${h}:/matrix ${BASE}_seurat_sing.h5:/matrix
done

```

When this is done, open up a new terminal window and set the working directory to a known location on your computer:

```
cd ~/Downloads/Dchs_scRNASeq_082025/3_dropletQC/
rsync -avzh -e ssh "<user_id>@hpcdtn01.rcd.clemson.edu:/path/to/results/DCHS_scRNASeq_081125/analysis/4_cellbender/*_sing.h5
```