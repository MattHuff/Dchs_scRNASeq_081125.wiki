This step is standard across single-cell pipelines.

## Obtaining Raw Reads

The raw reads were downloaded to the Palmetto Cluster from Azenta. The overall project directory name, under my main directory in MUSC's branch of the Palmetto Cluster, is `DCHS_scRNASeq_081125`. Within this directory, I stored the raw reads in a directory named `raw_data`, and all steps of the analysis are in their own `analysis` directory.

## 1. FastQC

Within the analysis directory, create a new sub-directory for FastQC:

```
mkdir 1_fastqc
cd 1_fastqc
```

Using your text editor of choice, paste the following into a file named `run_fastqc.qsh`:

```
#!/bin/bash

#SBATCH --job-name 1_Fastqc
#SBATCH --time=09:00:00
#SBATCH -p musc3

source ~/.bashrc
mamba activate fastqc
cd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/1_fastqc

for f in /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/raw_data/*_R*_001.fastq.gz
do
	filename=$(basename "$f")
	base="${filename%%.fastq*}"
	echo "filename $filename base $base"
	mkdir -p $base.fastQC

	fastqc -o $base.fastQC --threads 10 $f >& $base.fastQC.out
done
```

Run `sbatch run_fastqc.qsh` to queue this job on the server. If this gets killed before the jobs are finished, you may want to try running them individually in an interactive session (launched with `salloc -p musc3`. The walltime can be set by adding `--walltime 01:00:00`) Alternatively, you may need to save the samples that did not complete into a text file (`remaining_files2.txt`) and rerun the command as a `while` loop:

```
#!/bin/bash

#SBATCH --job-name 1_Fastqc
#SBATCH --time=09:00:00
#SBATCH -p musc3

source ~/.bashrc
mamba activate fastqc
cd /project/stefanoberto/musc/huffmat/DCHS_scRNASeq_081125/analysis/1_fastqc

cat remaining_files2.txt | while read f
do
	filename=$(basename "$f")
	base="${filename%%.fastq*}"
	echo "filename $filename base $base"
	mkdir -p $base.fastQC

	fastqc -o $base.fastQC --threads 10 $f >& $base.fastQC.out
done

```

## MultiQC

Make sure your mamba environment is active with `mamba activate fastqc`. This can be run in an interactive session or on its own. Remember to rename the standard output to something more informative, and only run this once all FastQC commands are complete.

```
multiqc .
mv multiqc_report.html Jordan_scRNASeq_raw_multiqc_report.html
```