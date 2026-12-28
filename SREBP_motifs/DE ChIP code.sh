#re-analysis of SREBF data from start
#dec 13 2026

#got DEGs from sheets - SREBF1-out.csv for all 3 

#got genes from genecode GTF
#get only genes
awk '$3=="gene"' gencode.v49.basic.annotation.gtf > genes.gtf

#intersect gene lists so that those in both SREBF1-2 are unique
#as genes from both 1 and 2 were used, subtract these from 1 only and 2 only
grep -F -x -v -f SREBF1-2_genes.txt SREBF1_genes.txt > only_SREBF1_genes.txt
grep -F -x -v -f SREBF1-2_genes.txt SREBF2_genes.txt > only_SREBF2_genes.txt

#get gene coor for those genes
awk 'NR==FNR {genes[$1]=1; next}
$3=="gene" {
    if (match($0, /gene_name "[^"]+"/)) {
        name=substr($0,RSTART+11,RLENGTH-12)
        if (name in genes) print
    }
}' only_SREBF1_genes.txt genes.gtf > SREBF1_genes_coor.gtf

#only_SREBF1_genes.txt genes.gtf > SREBF1_genes_coor.gtf
#only_SREBF2_genes.txt genes.gtf > SREBF2_genes_coor.gtf
#SREBF1-2_genes.txt genes.gtf > SREBF1-2_genes_coor.gtf

#get their promoter coord (-2000 to +500)
#save as get_prom.sh
awk 'BEGIN{OFS="\t"}
$3=="gene"{
 gene_name=$0
 sub(/.*gene_name "/,"",gene_name)
 sub(/".*/,"",gene_name)

 if($7=="+")
  print $1,$4-2001,$4+500,gene_name,".",$7;
 else if($7=="-")
  print $1,$5-501,$5+2000,gene_name,".",$7;
}' SREBF1_genes_coor.gtf > SREBF1_promoters.bed
#same for othr sets
#SREBF2_genes_coor.gtf > SREBF2_promoters.bed
#SREBF1-2_genes_coor.gtf > SREBF1-2_promoters.bed

#get ChIP-Seq IDR data as BED from ENCODE
#IDR thresholded peaks for robust peaks
#SREBF1-ENCFF486BXB- A549
wget -O SREBF1_ChIP-Seq.bed.gz https://www.encodeproject.org/files/ENCFF486BXB/@@download/ENCFF486BXB.bed.gz

#SREBF2-ENCFF716VWY- A549
wget -O SREBF2_ChIP-Seq.bed.gz https://www.encodeproject.org/files/ENCFF716VWY/@@download/ENCFF716VWY.bed.gz

#gunzip both
gunzip SREBF*_ChIP-Seq.bed.gz

#Now intersect with the genes to see if any promoter has peaks
#intersect with promoter coor
bedtools intersect -a SREBF1_promoters.bed -b SREBF1_ChIP-Seq.bed -wa -u > SREBF1_bound_genes.bed
bedtools intersect -a SREBF2_promoters.bed -b SREBF2_ChIP-Seq.bed -wa -u > SREBF2_bound_genes.bed
bedtools intersect -a SREBF1-2_promoters.bed -b SREBF1_ChIP-Seq.bed -u | bedtools intersect -a - -b SREBF2_ChIP-Seq.bed -u > SREBF1-2_bound_genes.bed

#extract promoter seq from coordinates
#use HOMER genome
bedtools getfasta -fi /home/iisertvm/anaconda3/envs/homer_env/share/homer/data/genomes/hg38/genome.fa -bed  SREBF1_bound_genes.bed -fo SREBF1_promoter_seqs.fa -s -nameOnly
bedtools getfasta -fi /home/iisertvm/anaconda3/envs/homer_env/share/homer/data/genomes/hg38/genome.fa -bed  SREBF1-2_bound_genes.bed -fo SREBF1-2_promoter_seqs.fa -s -nameOnly
bedtools getfasta -fi /home/iisertvm/anaconda3/envs/homer_env/share/homer/data/genomes/hg38/genome.fa -bed  SREBF2_bound_genes.bed -fo SREBF2_promoter_seqs.fa -s -nameOnly

#get bg genes
#genes that are non-DEGs in all 3 sets
#bg_genes.txt

#verify none of the bg genes are in any of the set
grep -F -x -q -f bg_genes.txt <(cat only_SREBF1_genes.txt only_SREBF2_genes.txt SREBF1-2_genes.txt) && echo "Match found" || echo "No match found"

#and check for duplicates
sort bg_genes.txt | uniq -d

#get bg_genes promoters
#get coord
awk 'NR==FNR {genes[$1]=1; next}
$3=="gene" {
    if (match($0, /gene_name "[^"]+"/)) {
        name=substr($0,RSTART+11,RLENGTH-12)
        if (name in genes) print
    }
}' bg_genes.txt genes.gtf > bg_genes_coor.gtf

#then prom
awk 'BEGIN{OFS="\t"}
$3=="gene"{
 gene_name=$0
 sub(/.*gene_name "/,"",gene_name)
 sub(/".*/,"",gene_name)

 if($7=="+")
  print $1,$4-2001,$4+500,gene_name,".",$7;
 else if($7=="-")
  print $1,$5-501,$5+2000,gene_name,".",$7;
}' bg_genes_coor.gtf > bg_genes_promoters.bed

#finally extract seq
bedtools getfasta -fi /home/iisertvm/anaconda3/envs/homer_env/share/homer/data/genomes/hg38/genome.fa -bed  bg_genes_promoters.bed -fo bg_genes_promoters.fa -s -nameOnly

#now let's do motif discovery
#will try STREME- with and without bg
#and also HOMER- with and without bg

conda activate meme

#create markov model of bg to use streme
fasta-get-markov bg_genes_promoters.fa -m 2 > bg_genes_promoters.mod

#MEME
meme SREBF1_promoter_seqs.fa -dna -p '8 --allow-run-as-root' -objfun de -neg bg_genes_promoters.fa -bfile bg_genes_promoters.mod -revcomp -nmotifs 5 -maxw 15 -o SREBF1_w_bg
meme SREBF2_promoter_seqs.fa -dna -p '8 --allow-run-as-root' -bfile bg_genes_promoters.mod -revcomp -nmotifs 5 -maxw 15 -oc SREBF2_w_bg
meme SREBF1-2_promoter_seqs.fa -dna -p '8 --allow-run-as-root' -objfun de -neg bg_genes_promoters.fa -bfile bg_genes_promoters.mod -revcomp -nmotifs 5 -maxw 15 -o SREBF1-2_w_bg

'''
#No STREME as the number of seq is less than 50
#STREME

# with bg
#e value thresh 0.05
streme --dna --o SREBF1_w_bg --p SREBF1_promoter_seqs.fa  --bfile bg_genes_promoters.mod --n bg_genes_promoters.fa --evalue --thresh 0.05
streme --dna --o SREBF2_w_bg --p SREBF2_promoter_seqs.fa  --bfile bg_genes_promoters.mod --n bg_genes_promoters.fa --evalue --thresh 0.05
streme --dna --o SREBF1-2_w_bg --p SREBF1-2_promoter_seqs.fa  --bfile bg_genes_promoters.mod --n bg_genes_promoters.fa --evalue --thresh 0.05

#without bg
streme --dna --o SREBF1_w_bg --p SREBF1_promoter_seqs.fa --evalue --thresh 0.05
streme --dna --o SREBF2_w_bg --p SREBF2_promoter_seqs.fa --evalue --thresh 0.05
streme --dna --o SREBF1-2_w_bg --p SREBF1-2_promoter_seqs.fa --evalue --thresh 0.05
'''
#now HOMER
#extract genes as txt from BED
awk '{print $4}' SREBF1_bound_genes.bed > hom_SREBF1_bound_genes.txt
awk '{print $4}' SREBF2_bound_genes.bed > hom_SREBF2_bound_genes.txt
awk '{print $4}' SREBF1-2_bound_genes.bed > hom_SREBF1-2_bound_genes.txt

#directly on gene lists using findMotifs.pl
#uses all other proms as bg
conda activate homer_env
#making length the same as STREME so 8-15
findMotifs.pl hom_SREBF1_bound_genes.txt human-p homer_srebf1_genes/ -start -2000 -end 500 -len 8,15 -p 8
findMotifs.pl hom_SREBF2_bound_genes.txt human-p homer_srebf2_genes/ -start -2000 -end 500 -len 8,15 -p 8
findMotifs.pl hom_SREBF1-2_bound_genes.txt human-p homer_srebf1-2_genes/ -start -2000 -end 500 -len 8,15 -p 8

#find genes from ChIP-Seq annotations from HOMER
!/usr/bin/env python3
import pandas as pd

# Read HOMER annotation file
peaks = pd.read_csv(
    "SREBF1_annot.txt",
    sep="\t"
)

# Read gene list
with open("SREBF1-2_genes.txt") as f:
    gene_list = set(line.strip() for line in f if line.strip())

# Overlap with Gene Name or Gene Alias
overlap = peaks[
    peaks["Gene Name"].isin(gene_list) |
    peaks["Gene Alias"].isin(gene_list)
]

# Save overlapping peaks
overlap.to_csv(
    "overlapping_peaks_SREBF1-bothset.txt",
    sep="\t",
    index=False
)

# Extract unique overlapping genes
genes = pd.unique(overlap["Gene Name"])

with open("overlapping_genes_SREBF1-bothset.txt", "w") as f:
    for gene in genes:
        if gene != "-":
            f.write(str(gene) + "\n")

print("Total peaks:", len(peaks))
print("Overlapping peaks:", len(overlap))
print("Unique overlapping genes:", len(genes))

#change for SREBF1, 2
#for both 1 and 2 set, use both peaks and then take an overlap

#for SREBF1 and 2
#find overlap
grep -Fxf overlapping_genes_SREBF1-bothset.txt overlapping_genes_SREBF2-bothset.txt > SREBF1-2_annot_genes.txt
