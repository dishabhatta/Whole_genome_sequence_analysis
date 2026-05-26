# Whole_genome_sequence_analysis

Author: DB

This is how I assemble the whole genome DNA shotgun sequences. All the work was done on the Clemson University HPCC: Palmetto with SLURM. Some of the programs were utilised through Clemson University Genomics and Bioinformatics Facility (CUGBF) and some were downloaded on personal accounts.

## WGS ASSEMBLY:

### Organizing data :

Make necessary directories (Windows 'folder' == Mac/Linux 'directory'); I have it organized by `wgs_datereceived` directory within 'data'.\
This contains the unzipped \*.fastq.gz files, both forward and reverse, that are demultiplexed. All the steps will happen within this directory.\
'data' is where all my sequence analysis takes place and I can distinguish between each new analysis is identified by daterecieved.\
'wgs_data' is where I backup all my unzipped fastq files from the seqeuncing company. I unzip all the files before analysis so having this copy helps in case the data gets deleted/corrupted.

```         
mkdir wgs_data | cd wgs_data | mkdir wgs_daterecieved# if you dont have this folder make it and back up your unzipped files here so you have an uncorrupted copy of the original data
wget # get the data from online Box or wherever they gave it to you
mkdir data  ## makes directory data if you already don't have one
cd data  ## goes to data
mkdir data/wgs_daterecieved  ## makes a new directory inside data
cp ./wgs_data/wgs_daterecieved/*.fastq.gz ./data/wgs_daterecieved/  ##copies over all the fastq.gz files into new folder
cd ./data/wgs_daterecieved/  ## goes to working folder 
gunzip *.fastq.gz  #unzips .gz files and removes the original from the folder so keep a copy of the original in wgs_data 
```

## Running the whole genome assembly pipeline

Input files: \*.fastq files for whole genome assembly

Output files and folders: each step produces multiple files eg: CM1_51A_S205_16S.txt, CM1_51A_S205_R1_001.fastq, CM1_51A_S205_R2_001.fastq, *CM1_51A_S205_trim*, *CM1_51A_S205_spades*: unzipped fastq files, folder containing trimmed sequences after trimgalore, folder containing assemblies in spades per sample/strain, quast, multiqc and any concatenated files or folders.

Create a `sample_id` file in the directory where you will run the pipeline which lists the names of all the sample file names. Basically I sent more than 30 strains for wgs so each sample name is the name of a strain.

```         
ls *R1_001.fastq |awk -F '_' '{print $1 "_" $2 "_" $3}' > ./sample_id
## for those filenames that have long names, use: ls *contigs.db | sed 's|\(.*\)_.*|\1|' > sample2 
```

#### to check if the for loop will work

```         
    for i in `cat sample_id`; do echo ${i}; done
```

#### this will print the file names on screen

I use CUGBF softwares for easier run, as I dont have to install all the softwares eg trimgalore\
To start, we need to create a conda environment before we start so we can contain all the softwares within an environment to avoid dependency interference and affecting your base environment.

```
conda create -n seekatz_wgs_assembly
```
I have clubbed all the assembly steps together. You can separate them if you need only portions of the assembly.\
open nano/yourfavoriteeditor and paste the following:

```         
#!/bin/sh
#SBATCH --job-name=wgs_pipeline
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=350G
#SBATCH --time=48:00:00

module load anaconda3/2023.09-0
source activate /home/$USER/.conda/envs/seekatz_wgs_assembly
module load samtools/1.13
module load prokka/1.14.5
module load bowtie2/2.5.4
module load spades/3.15.5


cd /scratch1/dbhatta/data/WGS_daterecieved/  


for i in `cat ./sample_id`; do
        ~/anaconda3/bin/trim_galore --fastqc --trim-n --paired ${i}_R1_001.fastq ${i}_R2_001.fastq --path_to_cutadapt ~/anaconda3/bin/cutadapt --output_dir ./${i}_trim/
        spades.py -o ./${i}_spades/ -1 ./${i}_trim/${i}_R1_001_val_1.fq -2 ./${i}_trim/${i}_R2_001_val_2.fq -k 55,77,127 --careful -t 8
        ~/anaconda3/bin/bowtie2-build ./${i}_spades/contigs.fasta ./${i}_spades/${i}_index #### I had bowtie2; you can use the one Rooksie has
        ~/anaconda3/bin/bowtie2 -x ./${i}_spades/${i}_index -1 ${i}_R1_001.fastq -2 ${i}_R2_001.fastq -S ./${i}_spades/sam_${i}.sam
        samtools view -b ./${i}_spades/sam_${i}.sam -o ./${i}_spades/bam_${i}.bam
        samtools sort ./${i}_spades/bam_${i}.bam -o ./${i}_spades/sort_${i}.bam
        samtools coverage ./${i}_spades/sort_${i}.bam | awk '{sum += $6}END{ print "Average = ", sum/NR}' > ./${i}_spades/${i}_average.txt
        prokka --outdir ./${i}_spades/prokka_${i} --prefix ${i} ./${i}_spades/contigs.fasta
        awk '!/^>/ { printf "%s", $0; n = "\n" } /^>/ { print n $0; n = "" } END { printf "%s", n }' ./${i}_spades/prokka_${i}/${i}.ffn > ./${i}_spades/prokka_${i}/${i}_sl.ffn
        grep -A1 "16S ribosomal RNA" ./${i}_spades/prokka_${i}/${i}_sl.ffn > ${i}_16S.txt
done

qstat -xf $PBS_JOBID
```
#### Please note: I had downloaded trimgalore and bowtie2 previously and was available in my base which is where I pulled them from. If you havent installed any software and are pulling from CUGBF softwares, just module load directly after activating /

## QUAST:

To calculate the quality metrics per genome assembly, I use QUAST

```         
#!/bin/sh
#SBATCH --job-name=quast
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=350G
#SBATCH --time=48:00:00

module load quast/5.0.2

cd /scratch1/dbhatta/data/WGS_daterecieved/  

for i in `cat sample_id`; do
        quast.py --output-dir ./${i}_spades/quast_${i}/ ./${i}_spades/contigs.fasta
done


```

## MULTIQC:

To see all Quast output in a single txt or html file, use this otherwise you will be pulling all info from separate html files from Quast for 30-50 samples and it will take ages.

```         
#!/bin/sh
#SBATCH --job-name=multiqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=350G
#SBATCH --time=48:00:00

module load multiqc/1.27.1

cd /scratch1/dbhatta/wgs/WGS_batchno/

multiqc ./*_spades/quast_*/ --dirs --outdir multiqc_batchno


```

Once the multiqc runs and creates the directory multiqc_batchno, copy the multiqc_quast.txt from the multiqc_results directory into your desktop and open it in Excel. You will have all the values Quast gives for all of your strains in one sheet, make a note of that in WGS_id_spades.xlsx

### Additionally, concatenate all the `*_16S.txt` files into a single text file and run the 16S one by one or in a combined script in both NCBI and EZBiocloud to get the 16S ids. Note them down in WGS_id_spades.xlsx.

```         
for i in `cat sample_id`; do sed -i '1{x;s/.*/fich=$(ps -p $PPID -o args=);fich=${fich##*\\} };echo ${fich%%.*}/e;G}' ${i}_16S.txt ; done # this adds the filename to the first line in the text
cat *_16S.txt > all_16S.txt
```

#### Now move `all_16S.txt` on your desktop to identify the 16S

### Do this for samplename_average.txt so you can get the depth of average in a single file as well and move it to your desktop

```         
cp ./*_spades/*_average.txt . #*_average.txt was in the spades folder, so I put it in the same folder as sample_id3
for i in `cat sample_id3`; do sed -i '1{x;s/.*/fich=$(ps -p $PPID -o args=);fich=${fich##*\\} };echo ${fich%%.*}/e;G}' ${i}_average.txt ; done
cat *_average.txt > all_average.txt
```
