awk '{print $2"\tcxl\texon\t"$3"\t"$4"\t.\t+\t.\tgene_id mergepeak_"$1";transcript_id mergepeak_"$1";"  }' ACR.bed | awk '$4>0 && $5>0 && $5>$4{print }' > ACR.gtf
featureCounts -p -T 10 -a ACR.gtf -o ACR_count /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/K40m.CXL.Lightseedling.ATAC1.u.s.bam /home/Bioinfoshare/cxl/ATAC/bam_files/BAMFile/K41m.CXL.Lightseedling.ATAC2.u.s.bam

sed 1d ACR_count |cut -f 1,7-10 > ACR_count.txt
sed 1d ACR_count |awk '{print $2"\t"$3"\t"$4"\t"$6"\t"$1}' > ACR_count.bed
rm merge.sort
rm merge.bed