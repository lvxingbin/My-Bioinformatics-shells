import os, sys
with open('extract_atac_anno.txt', 'w') as o:
    with open('cxl.gtf.Anno.txt') as data:
        intron = 0
        tss = 0
        exon = 0
        inter = 0
        total = 0
        tts=0
        for line in data:
            line = line.strip().split('\t')
            total += 1
            if 'exon' in line[8]:
                exon += 1
            elif 'TSS' in line[8] :
                tss += 1
            elif 'Intergenic' in line[8]:
                inter += 1
            elif 'intron' in line[8]:
                intron += 1
            elif 'TTS'in line[8]:
                tts+=1
        intron_p = format(intron / total * 100,'.4f')
        tss_p = format(tss / total * 100,'.4f')
        inter_p = format(inter / total * 100,'.4f')
        exon_p = format(exon / total * 100,'.4f')
        tts_p=format(tts/total*100,'.4f')
        o.write(f'intron:{intron_p}%\n')
        o.write(f'tss:{tss_p}%\n')
        o.write(f'tts:{tts_p}%\n')
        o.write(f'extron:{exon_p}%\n')
        o.write(f'intergenic:{inter_p}%\n')