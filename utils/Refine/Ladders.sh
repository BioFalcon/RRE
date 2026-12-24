#!/bin/bash
#Refinement (AncientMode), first step: the ladder model of every repeat of the run, and which of them go on.
#The ladder model of a repeat is its final model before refinement (FinalModel/: its seed and extension rounds merged).
#  1. Edge trim (LadderTrim.py, unless <trim> is 0): noisy match columns at both ends of the ladder alignment are
#     removed and the model is built again from the trimmed alignment. The ladder model stays fixed from here on.
#  2. Merge (LadderMerge.py): the consensi of all ladder models are aligned all against all (rmblastn); of two models
#     with >= <identity> % identity over >= <coverage> of both, and no window of <window> positions under
#     <window identity> %, one is kept.
#  3. Starting set of every model kept: the sequences of its own seed alignment (SeedSequences.py).
#
#Usage: Ladders.sh <dir with <Repeat>.stk and <Repeat>.hmm> <dir with the seed alignments, <Repeat>.stk> <trim 0|1>
#                  <identity> <coverage> <window> <window identity> <CPUs>
#Writes, in the current directory: ladders/<Repeat>.hmm, alignments/<Repeat>.stk (the alignment of that model, a link)
#and seeds/<Repeat>.fa (models kept), ladders.tsv (the trim of
#every model), ladders.consensus.fa, merge.tsv, merge_pairs.tsv, merge_blocked.tsv, kept.txt
set -uo pipefail
Final=$1; Seeds=$2; Trim=$3; Identity=$4; Coverage=$5; Window=$6; WindowId=$7; CPU=$8
S=$(dirname $(realpath $0))
mkdir -p trim all ladders seeds blast alignments
printf "model\tmatch_columns\tleft_trimmed\tright_trimmed\tmatch_columns_after\tcopies\tcopies_after\tstatus\n" > ladders.tsv
> ladders.consensus.fa
for h in $(ls ${Final}/*.hmm | sort -V);do
    n=$(basename ${h} .hmm)
    Line=""
    if [ ${Trim} != 0 ] && [ -s ${Final}/${n}.stk ];then
        Line=$(python3 ${S}/LadderTrim.py --stk ${Final}/${n}.stk --out trim/${n} 2> trim/${n}.err) || Line=""
    fi
    Status=$(echo "${Line}" | cut -f7)
    if [ "${Status}" == "trimmed" ] && hmmbuild --hand --dna --cpu 1 --informat stockholm --seed 1992 --fragthresh 1.0 --maxinsertlen 10 --eentexp \
            -n ${n} all/${n}.hmm trim/${n}.stk > /dev/null;then
        :
    else
        cp ${h} all/${n}.hmm
        L=$(awk '$1 == "LENG" {print $2; exit}' ${h})
        if [ ${Trim} == 0 ];then Line=$(printf "%s\t0\t0\t%s\tNA\tNA\tnot trimmed (--refineTrimEdges false)" ${L} ${L})
        elif [ -z "${Line}" ];then Line=$(printf "%s\t0\t0\t%s\tNA\tNA\tnot trimmed (the trim failed)" ${L} ${L})
        elif [ "${Status}" == "trimmed" ];then Line=$(printf "%s\t0\t0\t%s\tNA\tNA\tnot trimmed (the trimmed model could not be built)" ${L} ${L})
        fi
    fi
    printf "%s\t%s\n" ${n} "${Line}" >> ladders.tsv
    hmmemit -c all/${n}.hmm | sed "1s/.*/>${n}/" >> ladders.consensus.fa || exit 1
done

#All against all, with the scoring RepeatMasker uses for old repeats
Mat=${BLASTMAT:-/opt/RepeatMasker/Matrices/ncbi/nt}
[ -s ${Mat}/25p41g.matrix ] || { echo "ERROR: 25p41g.matrix not found in ${Mat} (set BLASTMAT to RepeatMasker's Matrices/ncbi/nt)"; exit 1; }
makeblastdb -in ladders.consensus.fa -dbtype nucl -out blast/db > /dev/null || exit 1
BLASTMAT=${Mat} rmblastn -query ladders.consensus.fa -db blast/db -num_threads ${CPU} \
    -matrix 25p41g.matrix -gapopen 21 -gapextend 6 -word_size 6 -xdrop_ungap 360 -xdrop_gap 90 -xdrop_gap_final 180 \
    -min_raw_gapped_score 180 -complexity_adjust -dust no -max_target_seqs 100000 \
    -outfmt "6 qseqid sseqid qstart qend sstart send pident length score qlen slen qseq sseq" > blast/blast.tsv || exit 1
python3 ${S}/LadderMerge.py ladders.consensus.fa blast/blast.tsv . ${Identity} ${Coverage} ${Window} ${WindowId} || exit 1

for n in $(cat kept.txt);do
    cp all/${n}.hmm ladders/${n}.hmm
    if [ -s trim/${n}.stk ] && [ "$(awk -F'\t' -v n=${n} '$1 == n {print $8}' ladders.tsv)" == "trimmed" ];then ln -s $(realpath trim/${n}.stk) alignments/${n}.stk
    elif [ -s ${Final}/${n}.stk ];then ln -s $(realpath ${Final}/${n}.stk) alignments/${n}.stk; fi
    if [ -s ${Seeds}/${n}.stk ];then python3 ${S}/SeedSequences.py ${Seeds}/${n}.stk seeds/${n}.fa || exit 1; fi
    [ -s seeds/${n}.fa ] || { echo "ERROR: no seed sequences for ${n}"; exit 1; }
done
echo "$(grep -c '>' ladders.consensus.fa) ladder models, $(awk -F'\t' 'NR > 1 && $8 == "trimmed"' ladders.tsv | wc -l) trimmed at an edge, $(wc -l < kept.txt) kept after the merge"
