
# $1,$2,$3 are ATAC-seq1 ATAC-seq2  ATAC-seqInput
# $4,$5,$6

########   Configuration Here ##################


RawDataPath="/home/MKBiolab/Rawdata/MK11"
BaseName="Iin_Leaf"
ATAC1_R1="MK262_R1.fq.gz"
ATAC1_R2="MK262_R2.fq.gz"
ATAC2_R1="MK263_R1.fq.gz"
ATAC2_R2="MK263_R2.fq.gz"
Input_R1="MK266_R1.fq.gz"
Input_R2="MK266_R2.fq.gz"


ref_fa="/home/MKBiolab/Ref_Genome2/Isatis_indigotica_SongLan/Isatis.genome.fa"              #基因组的fa文件绝对路径
ref_index="/home/MKBiolab/Ref_Genome2/Isatis_indigotica_SongLan/Isatis.genome"             #基因组的bowtie2绝对路径
gtf="/home/MKBiolab/Ref_Genome2/Isatis_indigotica_SongLan/Isatis_indigotica_change_name_updata.gtf"  #基因组的gtf文件绝对路径
GeneBed="/home/MKBiolab/Ref_Genome2/Isatis_indigotica_SongLan/Isatis_indigotica_change_name_updata.gene.bed"

#MotifFile=


echo ${RawDataPath}/${ATAC1_R1}


mkdir 00.FilteredData 01.Mapping_And_DataStat 02.PeakCalling 03.IGV_Files 04.GO_KEGG 05.motif 09.Bam_and_TMPFile

#######################################################
cd 09.Bam_and_TMPFile

trim_galore -j 30 --nextera --gzip --basename ${BaseName}.ATAC1 --paired ${RawDataPath}/${ATAC1_R1} ${RawDataPath}/${ATAC1_R2}
trim_galore -j 30 --nextera --gzip --basename ${BaseName}.ATAC2 --paired ${RawDataPath}/${ATAC2_R1} ${RawDataPath}/${ATAC2_R2}
trim_galore -j 30 --nextera --gzip --basename ${BaseName}.Input --paired ${RawDataPath}/${Input_R1} ${RawDataPath}/${Input_R2}


wait
bowtie2 -X 1000 -p 30 -x $ref_index -1 ${BaseName}.ATAC1\_val_1.fq.gz -2 ${BaseName}.ATAC1\_val_2.fq.gz -S ${BaseName}.ATAC1.sam 2> ${BaseName}.ATAC1.maplog
bowtie2 -X 1000 -p 30 -x $ref_index -1 ${BaseName}.ATAC2\_val_1.fq.gz -2 ${BaseName}.ATAC2\_val_2.fq.gz -S ${BaseName}.ATAC2.sam 2> ${BaseName}.ATAC2.maplog
bowtie2 -X 1000 -p 30 -x $ref_index -1 ${BaseName}.Input\_val_1.fq.gz -2 ${BaseName}.Input\_val_2.fq.gz -S ${BaseName}.Input.sam 2> ${BaseName}.Input.maplog
wait

samtools view -Sb -F 4 -q 30 ${BaseName}.ATAC1.sam -o ${BaseName}.ATAC1.u.bam -@ 30
samtools sort ${BaseName}.ATAC1.u.bam -o ${BaseName}.ATAC1.u.s.bam -@ 30
samtools rmdup ${BaseName}.ATAC1.u.s.bam ${BaseName}.ATAC1.u.s.r.bam 2> ${BaseName}.ATAC1.PCRdup

samtools view -Sb -F 4 -q 30 ${BaseName}.ATAC2.sam -o ${BaseName}.ATAC2.u.bam -@ 30
samtools sort ${BaseName}.ATAC2.u.bam -o ${BaseName}.ATAC2.u.s.bam -@ 30
samtools rmdup ${BaseName}.ATAC2.u.s.bam ${BaseName}.ATAC2.u.s.r.bam 2> ${BaseName}.ATAC2.PCRdup

samtools view -Sb -F 4 -q 30 ${BaseName}.Input.sam -o ${BaseName}.Input.u.bam -@ 30
samtools sort ${BaseName}.Input.u.bam -o ${BaseName}.Input.u.s.bam -@ 30
samtools rmdup ${BaseName}.Input.u.s.bam ${BaseName}.Input.u.s.r.bam 2> ${BaseName}.Input.PCRdup

rm *sam *u.bam *r.bam


#########Call Peak########

#ATAC-seq

macs3 callpeak -q 0.05 -t ${BaseName}.ATAC2.u.s.bam  -c ${BaseName}.Input.u.s.bam -f BAMPE -g 3e+8 --nomodel --shift 100 --extsize 200 -n ${BaseName}.ATAC2.MACS                 

macs3 callpeak -q 0.05 -t ${BaseName}.ATAC1.u.s.bam  -c ${BaseName}.Input.u.s.bam -f BAMPE -g 3e+8 --nomodel --shift 100 --extsize 200 -n ${BaseName}.ATAC1.MACS  

######### idr #################

idr -s ${BaseName}.ATAC1.MACS*narrow*eak ${BaseName}.ATAC2.MACS*narrow*eak 

wait
cut -f1,2,3 idrValues.txt |sort -k1,1 -k2,2n > ${BaseName}.TMP

##### sys.argv[2] = ATAC or ChIP, the output is ${BaseName}.bed
python /home/MKBiolab/MKscript/ChIPPipelineScript/IDR.addname.py ${BaseName}.TMP ATAC

rm ${BaseName}.TMP

##### AnnotatePeak ########
annotatePeaks.pl ${BaseName}.bed $ref_fa -gtf $gtf -gid > ${BaseName}.bed.PeakAnno.xls



####### bw file ########
for i in *s.bam;do samtools index $i $i.bai ;done

bamCoverage --numberOfProcessors 30 -o ${BaseName}.ATAC1.bw --normalizeUsing RPKM --binSize 2 -b ${BaseName}.ATAC1.u.s.bam
bamCoverage --numberOfProcessors 30 -o ${BaseName}.ATAC2.bw --normalizeUsing RPKM --binSize 2 -b ${BaseName}.ATAC2.u.s.bam
bamCoverage --numberOfProcessors 30 -o ${BaseName}.Input.bw --normalizeUsing RPKM --binSize 2 -b ${BaseName}.Input.u.s.bam

bamCompare -b1 ${BaseName}.ATAC1.u.s.bam -b2 ${BaseName}.Input.u.s.bam -o ${BaseName}.ATAC1.BC.bw -p 30
bamCompare -b1 ${BaseName}.ATAC2.u.s.bam -b2 ${BaseName}.Input.u.s.bam -o ${BaseName}.ATAC2.BC.bw -p 30

######## Correlation ############

multiBigwigSummary BED-file -b ${BaseName}.ATAC1.bw ${BaseName}.ATAC2.bw  ${BaseName}.Input.bw  -o ${BaseName}.Corrlation.npz --BED ${BaseName}.bed -p 30
                                                                                                                                                                                                                                 
plotCorrelation  -in ${BaseName}.Corrlation.npz --corMethod spearman --skipZeros --plotTitle ${BaseName} --whatToPlot heatmap --colorMap RdYlBu --plotNumbers -o ${BaseName}.Corrlation.png --outFileCorMatrix ${BaseName}.Corrlation.tab     

#########  ATAC-seq Profile ######                                                                                               
computeMatrix scale-regions -R $GeneBed -S ${BaseName}.ATAC1.BC.bw --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o ${BaseName}.ATAC1.BC.mat.gz --numberOfProcessors 30

computeMatrix scale-regions -R $GeneBed -S ${BaseName}.ATAC2.BC.bw --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o ${BaseName}.ATAC2.BC.mat.gz --numberOfProcessors 30  

plotProfile -m ${BaseName}.ATAC1.BC.mat.gz  -out ${BaseName}.ATAC1.profile.png 
plotProfile -m ${BaseName}.ATAC2.BC.mat.gz  -out ${BaseName}.ATAC2.profile.png 


################  Mapping Stat #################


echo "Library" >> STATTMP00;echo ${BaseName}.ATAC1 >> STATTMP00;echo ${BaseName}.ATAC2 >> STATTMP00; echo ${BaseName}.Input >> STATTMP00

echo "RawData_R1" >> STATTMP01
for ii in ${ATAC1_R1} ${ATAC2_R1} ${Input_R1};do echo $ii ;done >> STATTMP01
echo "RawData_R2" >> STATTMP02
for ii in ${ATAC1_R2} ${ATAC2_R2} ${Input_R2};do echo $ii ;done >> STATTMP02

echo "FilteredData_R1" >> STATTMP03
for ii in ${BaseName}.ATAC1\_val_1.fq.gz ${BaseName}.ATAC2\_val_1.fq.gz  ${BaseName}.Input\_val_1.fq.gz;do echo $ii ;done >> STATTMP03
echo "FilteredData_R2" >> STATTMP04
for ii in ${BaseName}.ATAC1\_val_2.fq.gz ${BaseName}.ATAC2\_val_2.fq.gz ${BaseName}.Input\_val_2.fq.gz  ;do echo $ii ;done >> STATTMP04

echo "RawData_Reads_Number" >> STATTMP05
zcat {RawDataPath}/${ATAC1_R1} | grep -c "@" >> STATTMP05; zcat ${RawDataPath}/${ATAC2_R1} | grep -c "@" >> STATTMP05; zcat ${RawDataPath}/${Input_R1}  | grep -c "@" >> STATTMP05

echo "FilteredData_Reads_Number" >> STATTMP06
for i in *maplog;do grep "reads; of these:" $i|cut -d " " -f1;done > STATTMP06
echo "Mapping_Rate" >> STATTMP07
for i in *log;do grep over $i|cut -d " " -f1;done > STATTMP07

echo "UniquelyMapping_Rate" >> STATTMP08                                                                                         
for i in *maplog;do grep "aligned concordantly exactly 1 time" $i|cut -d " " -f5,6;done > STATTMP08

echo "PCR_duplicates" >> STATTMP09 
for i in *PCRdup;do tail -1 $i |cut -d " " -f6;done > STATTMP09

paste STATTMP* > Map.QC.stat.xls         
rm STATTMP*


######### mv Data to each Dir #######
#mkdir 00.FilteredData 01.Mapping_And_DataStat 02.PeakCalling 03.IGV_Files 04.GO_KEGG 05.motif 09.Bam_and_TMPFile

mv *val*gz ../00.FilteredData
mv *bw ../03.IGV_Files
mv Map.QC.stat.xls   ../01.Mapping_And_DataStat
mv ${BaseName}.bed.PeakAnno.xls ../02.PeakCalling
cp ${BaseName}.bed ../02.PeakCalling
mv ${BaseName}.bed ../03.IGV_Files
mv *png ../01.Mapping_And_DataStat
mv **narrow*eak ../02.PeakCalling


                                                                                                                    
                                                             
  



















