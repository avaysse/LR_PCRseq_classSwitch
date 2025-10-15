#! /bin/bash
##############################################################################################################
#                                                                                                            #  
#                                                                                                            #
   COPYRIGHT="Copyright (C) 2025 Institut Pasteur"                                                           #
## ### AUTHORS: A. Vaysse
## ### TEAM: GIIC, Institut Pasteur
## ### Date: 2025
#                                                                                                            #
#  This code is shared under a free software licence:  `                                                     #
#  you can  redistribute it  and/or modify it  under the terms  of the GNU General Public License as         #
#  published by the Free Software Foundation, either version 3 of the License,                               #
#  or (at your option) any later version.                                                                    #
#                                                                                                            #
#  This code is distributed in the hope that it will be useful,  but WITHOUT ANY WARRANTY;  without even     #
#  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public  #
#  License for more details.                                                                                 #
#                                                                                                            #
#  You should have received a copy of the  GNU General Public License along with this program.  If not, see  #
#  <http://www.gnu.org/licenses/>.                                                                           #
#                                                                                                            #
##############################################################################################################


#########################################################################################
#                                                                                       #
########### SETUP ###########
workingFolder=[Removed since it depends on your file organisation]
dataFolder=[Removed since it depends on your file organisation]
minimap=[depends on your minimap installation]



chr=12

startIgG1=113326440
  endIgG1=113427620
spacer=5000

Sl_start=113330523; Sl_end=113338845 # gamma1 start & end: switch region of lower (l) genomic coordinates
Sh_start=113422730; Sh_end=113426755 # mu start & end: switch region of higher (h) genomic coordinates


cd $workingFolder


#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### QC, Mapping & filtering ###########

# ### QC 
mkdir -p 1.QC
fastqc -o 1.QC $(ls $dataFolder/*.bam) &> 1.QC/fastqc.log

multiqc 1.QC &> 1.QC/multiqc.log
mv multiqc_data multiqc_report.html 1.QC

# ### Mapping
# Mus_musculus.GRCm38.dna.primary_assembly.fa.gz was  DL from Ensembl
REF_mini=GRCm38.mmi 
minimap=minimap2/minimap2
minimapOptions=" -a -Y --MD --cs=long -x map-hifi -x splice:hq -C0 -un --splice-flank=no --junc-bonus=0 --eqx"
# In a previous run I generated GRCm38.mmi  using:
# ${minimap} $minimapOptions -d $REF_mini $REF_FASTA > mmi.log


# ### Filter the mapped 
# to keep only reads mapping to both end of the region

mkdir depths lengths regionBams fullBams mappingLogs

for fasqFile in *.fastq.gz;
do 
  sample=${fasqFile%--*}
  sample=${sample#demultiplex.}
  sample=$(grep $sample getSmpName )
    if [[ $sample =~ IgG1 ]]  
      then
        ig=IgG1
        leftLim=$startIgG1
        rightLim=$endIgG1
      else
        ig=IGA
        leftLim=$startIGA
        rightLim=$endIGA
  fi
  echo $fasqFile ${sample} $ig $leftLim $rightLim


  ${minimap} $minimapOptions -t 8 -o ${sample}.sam $REF_mini $fasqFile &> mappingLogs/${sample}.minmap.log
  
  samtools view -S -b ${sample}.sam > ${sample}.bam
  samtools sort ${sample}.bam -o ${sample}.sorted.bam
  samtools index ${sample}.sorted.bam
  rm ${sample}.sam ${sample}.bam 

  samtools view -b ${sample}.sorted.bam ${chr}:$leftLim-$((leftLim+spacer)) -o step1.bam
  samtools index step1.bam
  samtools view -b step1.bam 12:$((rightLim-spacer))-$rightLim -o region_CSR_${sample}.bam
  rm step1.bam step1.bam.bai
  
  samtools depth region_CSR_${sample}.bam > depths/region_CSR_${sample}.depth
  samtools view region_CSR_${sample}.bam | awk '{print length($10)}' > lengths/region_CSR_${sample}.matchingReadsLength
  mv region_CSR_${sample}.bam* regionBams
  mv ${sample}.sorted.bam* fullBams
done

cd $scratch
mkdir -p $workingFolder/3.mapping
mv depths fullBams lengths regionBams mappingLogs $workingFolder/3.mapping
cd $workingFolder/3.mapping

cd $workingFolder/3.mapping
samtools index -M regionBams/*

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #

###########################################
########### define the junctions ###########
###########################################


# #### function cigarToGap
# @input: sam format output
# @output: a table with NO header, the columns are : 
#          - chr
#          - lower coordiante of the junction
#          - higher coordiante of the junction
#          - name of the read
#          - non matching CIGAR after the lower coordinate
#          - non matching CIGAR after the higher coordinate
#          - indication if it is properly a single gap
# todo: add read size
# Warning: 
# - befBreak: last base before the gap assuming a 1 based position, first base of the gap assuming a 0 based position
# - aftBreak last base of the gap assuming a 1 based position, first base after the gap assuming a 0 based position
# Proper bed being a 0 based file the gap is [befBreak,aftBreak)
function cigarToGap() {
  awk -F "\t" -v OFS="\t" -v chr=12 '
  {
    readID=$1
    posdep=$4-1
    running=0
    
    
    # get each element of the CIGAR string into an element of an array
    cigar_string=$6; 
    gsub("[MIDNSHPX=]","&_",cigar_string);
    sub("_$","",cigar_string);
    split(cigar_string,cigar,"_"); 
    
    recordingGap=0
    for(i=1; i<=length(cigar);++i){
      elemKind  = substr(cigar[i],length(cigar[i]),1)
      elemLength= cigar[i];  sub(".$","",elemLength)
      # print cigar[i], elemLength, elemKind
  
      # we may have a start
      if(elemKind == "=" && recordingGap==0) {
        cigarBeforeN=""
      }
  
      if( elemKind ~ /[^=N]/ && recordingGap==0) {
        cigarBeforeN=cigarBeforeN""cigar[i]
      }
  
      # we have a gap
      if(elemKind == "N" ) {
        
        if(recordingGap==0){
          befBreak=posdep+running; 
          complexGap="simpleGap"
          recordingGap=1
        }
        else { # recordingGap==1
          complexGap="complexGap"
        }
        
        aftBreak=posdep+running+elemLength
        cigarAfterN=""
      }
      
      #After the gap
      if( elemKind ~ /[^=N]/ && recordingGap==1) {
        cigarAfterN=cigarAfterN""cigar[i]
      }
  
      if(elemKind == "=" && recordingGap==1) {
        if(cigarBeforeN==""){cigarBeforeN="-"}
        if(cigarAfterN==""){cigarAfterN="-"}
        print chr,befBreak,aftBreak,readID,cigarBeforeN,cigarAfterN,complexGap
        recordingGap=0
        cigarBeforeN="" # case "=" is end AND start of the gap

      }
  
      # update running for elements consuming reference (NB: starting position is after the first S)
      if(elemKind ~ /[MD=XN]/) { running=running+elemLength}
    }
  
  }' $1 
} 

mkdir -p 4.breaks
for i in 3.mapping/regionBams/*bam;
do
  a=$(echo $i | sed 's .*/ 4.breaks/ ;s/.bam/breaks.bed/')
  echo $i $a
  samtools view $i | cigarToGap  | sort -k1,1n -k4,4 -k2,2n -k3,3n | uniq  >  $a
done

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### Estimate resection ###########

# #### function distance_to_switch
# @input: output of cigarToGap + name of the sample/analysis processed
# @output: 2 files and the main output in stdout
#          - list of invalid junction (gaps) with at least 1 coordiante far from the switch region
#          - list of read with more than 1 mapping that lead to a valid junction
#          - in stdout the same table as cigarToGap with added columns indicating the resection distance (the distance of the junction coordinate beyond the switch region

# must define region in advance
# eg: 
# Sl_start=113260235; Sl_end=113264681 # alpha start & end: switch region of lower (l) genomic coordinates
# Sh_start=113422730; Sh_end=113426755 # mu start & end: switch region of higher (h) genomic coordinates
#
# TODO: rename start & end varaiables to increase clarity
function distance_to_switch() {
	input_file=$1
	analyID=$2

	outReadsWithnonswitchGaps=invalid_Gaps_far_from_switch_${analyID}.tsv
	outReadsWithSeveralGapsOK=reads_with_several_proper_Gaps_${analyID}.tsv

	head -1 ${input_file} > $outReadsWithnonswitchGaps
	head -1 ${input_file}  | awk '{print $0"\tdistSwitchBefore\tdistswitchAfter"}'> $outReadsWithSeveralGapsOK

	awk -v OFS="\t" -v limitDistToSwitch=1e4 -v col_readID=1 \
	    -v start_low_bound=$Sl_start -v start_high_bound=$Sl_end -v startCol=4 \
	    -v   end_low_bound=$Sh_start -v   end_high_bound=$Sh_end -v   endCol=5 \
        '
          function abs(a)   { return a<0?-a:a}
          function min(a,b) { return a<b?a:b }
          # get the distance from break poit to switch region
          NR==1{print $0"\tdistSwitchBefore\tdistswitchAfter"; next}
          { 
            if($startCol>=start_low_bound && $startCol<=start_high_bound){
              distStart=0
            }
            else {
              distStart=min(abs($startCol-start_low_bound), abs($startCol-start_high_bound))
            }
            
            if($endCol>=end_low_bound && $endCol<=end_high_bound){
              distEnd=0
            }
            else {
              distEnd=min(abs($endCol-end_low_bound),abs($endCol-end_high_bound))
            }
          }
      
          # failed gap: reads may have failed gaps and gap OK
          distStart >= limitDistToSwitch || distEnd >= limitDistToSwitch {print $0 >> "'"$outReadsWithnonswitchGaps"'"} 
      
          # proper gap: reads with alternate mappings may have more than one proper gap => to be handled separately 
          distStart  < limitDistToSwitch && distEnd  < limitDistToSwitch {
            nbGap[$col_readID]++; 
            if(nbGap[$col_readID]==1) 
              toPrint[$col_readID]=$0"\t"distStart"\t"distEnd; 
            else 
              print $0"\t"distStart"\t"distEnd >> "'"$outReadsWithSeveralGapsOK"'" 
          } 
          END{
              for(i in nbGap){
                if(nbGap[i]==1)
                {# proper gaps of reads having only one proper gap
                  print toPrint[i] 
                }
                else{#first gap observed for reads having several proper gaps
                  print toPrint[i] >> "'"$outReadsWithSeveralGapsOK"'"
                }
              }
          }
        ' ${input_file}
}

distance_to_switch allBreaks_${analyID}.tsv ${analyID} > filtered_breaks_resecDist_${analyID}.tsv

# collapse the junctions to keep 1 line per junction with the number of read supporting it + merge from several samples
breaks_withnbReads() {
 cut -f1-3,5-9 $1 | sort | uniq -c | awk -v OFS="\t" -v sample=$2 -v grp=$3  '{$(NF+1)=grp"\t"sample"\t"$1}1' | cut -f2- | cut -f-5,7-
}
(
    breaks_withnbReads $distFolder/region_CSR_TM17-IgG1-rep3-WT-639027_distToSwitch.tsv TM17 WT
    breaks_withnbReads $distFolder/region_CSR_TM22-IgG1-rep4-WT-639023_distToSwitch.tsv TM22 WT
    breaks_withnbReads $distFolder/region_CSR_TM18-IgG1-rep3-PolQ-639028_distToSwitch.tsv TM18 PolQ
    breaks_withnbReads $distFolder/region_CSR_TM23-IgG1-rep4-PolQ-639022_distToSwitch.tsv TM23 PolQ
    breaks_withnbReads $distFolder/region_CSR_TM19-IgG1-rep3-Shld1-636777_distToSwitch.tsv TM19 Shld1
    breaks_withnbReads $distFolder/region_CSR_TM24-IgG1-rep4-Shld1-636771_distToSwitch.tsv TM24 Shld1
    breaks_withnbReads $distFolder/region_CSR_TM27-IgG1-rep5-Shld1-652172_distToSwitch.tsv TM27 Shld1
    breaks_withnbReads $distFolder/region_CSR_TM28-IgG1-rep5-Shld1-650554_distToSwitch.tsv TM28 Shld1
    breaks_withnbReads $distFolder/region_CSR_TM20-IgG1-rep3-Shld1_Polq-636775_distToSwitch.tsv TM20 Shld1_Polq
    breaks_withnbReads $distFolder/region_CSR_TM21-IgG1-rep3-Shld1_Polq-636776_distToSwitch.tsv TM21 Shld1_Polq
    breaks_withnbReads $distFolder/region_CSR_TM25-IgG1-rep4-Shld1_Polq-636772_distToSwitch.tsv TM25 Shld1_Polq
    breaks_withnbReads $distFolder/region_CSR_TM26-IgG1-rep4-Shld1_Polq-636779_distToSwitch.tsv TM26 Shld1_Polq
)  > ${this}_distinctGap.tsv

#                                                                                       #
#########################################################################################
