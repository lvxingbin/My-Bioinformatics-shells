'''
bamCompare -b1 /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/K40m.CXL.Lightseedling.ATAC1.u.s.bam -b2 /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/Histone.LightSeedlings.ChIPinput.u.s.bam -o cxl.ATAC1.BC.bw -p 30
wait
bamCompare -b1 /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/K41m.CXL.Lightseedling.ATAC2.u.s.bam -b2 /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/Histone.LightSeedlings.ChIPinput.u.s.bam -o cxl.ATAC2.BC.bw -p 30
'''
wait
mv High_with_trend High
mv Low_with_trend Low
mv None_with_trend None
bam_dir="/home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/expressionplot"
filename="C1m.CXL.LightSeedlings.H3K27me3-ChIP-1"
bw_file="${bam_dir}/${filename}.u.s.r.bam.BC.bw"
computeMatrix scale-regions -R High Low None -S "${bw_file}" --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o ${filename}.BC.mat.gz --numberOfProcessors 30
wait
#computeMatrix scale-regions -R highs.bed lows.bed nones.bed -S cxl.ATAC2.BC.bw --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o cxl.ATAC2.BC.mat.gz --numberOfProcessors 30  
wait
plotProfile -m ${filename}.BC.mat.gz  -out ${filename}.profile.png --colors '#FF0000' '#38C1F3' '#8048AA' 
#plotProfile -m cxl.ATAC2.BC.mat.gz  -out cxl.ATAC2.profile.png 
run.sh (END)



bamCoverage --numberOfProcessors 30 -o  Histone.LightSeedlings.ChIPinput.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b Histone.LightSeedlings.ChIPinput.u.s.bam 
bamCoverage --numberOfProcessors 30 -o  K41m.CXL.Lightseedling.ATAC2.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b  K41m.CXL.Lightseedling.ATAC2.u.s.bam
bamCoverage --numberOfProcessors 30 -o  K40m.CXL.Lightseedling.ATAC1.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b  K40m.CXL.Lightseedling.ATAC1.u.s.bam 
wait
for 1 in Histone.LightSeedlings.ChIPinput K41m.CXL.Lightseedling.ATAC2 K40m.CXL.Lightseedling.ATAC1
do
computeMatrix reference-point \
-R High Low None \
-S /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/$1.bin2RPKM.bw \
--beforeRegionStartLength 2000 \
--afterRegionStartLength 2000 \
-o $1.rfp.matrix.mat.gz \
-bs 2 \
--skipZeros \
--numberOfProcessors $2
wait

plotHeatmap -m $1.rfp.matrix.mat.gz -out $1.Heatmap1.png
plotProfile -m $1.rfp.matrix.mat.gz -out $1.matrix.mat.gz.rfp.png
done


#!/bin/bash
mv High_with_trend High
mv Low_with_trend Low
mv None_with_trend None
wait
num_processors=30

bam_dir="/home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/expressionplot"
filename="C1m.CXL.LightSeedlings.H3K27me3-ChIP-1"
#regions_file="/path/to/your/regions.bed"  
#for filename in C1m.CXL.LightSeedlings.H3K27me3-ChIP-1.u.s.r.bam.BC.bw C3m.CXL.LightSeedlings.H3K4me3-ChIP-1.u.s.r.bam.BC.bw C5m.CXL.LightSeedlings.H3K27ac-ChIP-1.u.s.r.bam.BC.bw; do
        bw_file="${bam_dir}/${filename}.u.s.r.bam.BC.bw"
        computeMatrix reference-point -R High Low None -S "${bw_file}" --beforeRegionStartLength 2000 --afterRegionStartLength 2000 -o "${filename}.rfp.matrix.mat.gz" -bs 2 --skipZeros --numberOfProcessors "${num_processors}" & 
        wait
        plotHeatmap -m "${filename}.rfp.matrix.mat.gz" -out "${filename}.Heatmap1.png"
        plotProfile -m "${filename}.rfp.matrix.mat.gz" -out "${filename}.matrix.mat.gz.rfp.png"
done