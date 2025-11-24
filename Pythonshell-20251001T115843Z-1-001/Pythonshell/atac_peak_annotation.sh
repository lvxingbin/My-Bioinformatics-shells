bed1=K41m.CXL.Lightseedling.ATAC2.u.s.bam.AtAc_summits.bed
bed2=K40m.CXL.Lightseedling.ATAC1.u.s.bam.AtAc_summits.bed
gtf=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta.all.gtf
ref=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta
idr -s *narrowpeak
cut -f1,2,3 idrValues.txt | sort -k1,1 -k2,2n > TMP
annotatePeaks.pl $bed1或($TMP) $ref -gtf $gtf -gid > $1.k41m.gtf.Anno.txt
annotatePeaks.pl $bed2或($TMP)$ref -gtf $gtf -gid > $1.k40m.gtf.Anno.txt

cut -f8 cxl.gtf.Anno.txt|cut -d' ' -f1| sort |uniq
#gff=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta.all.gff


#annotatePeaks.pl YourBedFile $ref -gff $gff -gid > $1.gtf.Anno.txt