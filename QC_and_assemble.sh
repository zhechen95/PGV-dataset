#!/bin/bash


#VLP  and Bulk meta


fastp  --cut_by_quality3 -W 4 -M 20 -n 5 -c -l 50 -w 30 -i $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}.R1.fq.gz -o ${ID[$PBS_ARRAYID]}.fastp.R1.fq.gz -I $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}.R2.fq  -O ${ID[$PBS_ARRAYID]}.fastp.R2.fq.gz

Soft/bowtie2-2.4.2-linux-x86_64/bowtie2 -p 20 -x /sus_scrofa/index/scrofa_bow2 -1 $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}.fastp.R1.fq.gz -2 $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}.fastp.R2.fq.gz |samtools view --threads 10  -bS -o ${ID[$PBS_ARRAYID]}.bam


megahit --k-min 21 --k-max 141 --k-step 12 --min-contig-len 800 -m 0.4 -t 40 -1 $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}_1_clean.fastq -2 $INPUT/${ID[$PBS_ARRAYID]}/${ID[$PBS_ARRAYID]}_2_clean.fastq  -o ./megahit_out


#HiFi


ccs $INPUT/${ID[$PBS_ARRAYID]}.bam ${ID[$PBS_ARRAYID]}_CCS_subreads.fasta.gz


/Software/canu-2.1.1/build/bin/canu -p ${ID[$PBS_ARRAYID]} -d ./ genomeSize=100m maxInputCoverage=1000 minInputCoverage=5 stopOnLowCoverage=5  batMemory=55 gridEngineThreadsOption='--cpus-per-task THREADS' maxThreads=8 -pacbio-hifi ${ID[$PBS_ARRAYID]}_CCS_subreads.fasta.gz