#===========virsorter2================

virsorter run -d miniconda3/envs/vs2/db -j 8 --include-groups dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae -i $INPUT/${ID[$PBS_ARRAYID]}/1.assemb/megahit_out/final.contigs.fa   -w ./



#==========vibrant2===================

VIBRANT_run.py -t 6 -i $INPUT/${ID[$PBS_ARRAYID]}/1.assemb/megahit_out/final.contigs.fa -folder ./ -d /software/ViWrap/ViWrap_db2/VIBRANT_db/databases/ -m /hl/software/ViWrap/ViWrap_db2/VIBRANT_db/files


#=========DeepVirFinder===============

python /hl/miniconda3/envs/dvf/DeepVirFinder-master/dvf.py -c 8 -i $INPUT/${ID[$PBS_ARRAYID]}/1.assemb/megahit_out/final.contigs.fa -o ./

