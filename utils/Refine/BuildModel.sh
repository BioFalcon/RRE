#!/bin/bash
#Refinement (AncientMode): the model of one repeat for one round.
#Every sequence of its set is aligned to its ladder model, which stays the same in every round (hmmalign --trim: ends
#that do not align are cut). The set is <Repeat>.fa (its seed sequences: round 0, or a round after it won fewer than
#the minimum of joined sequences) or <Repeat>.bed (the joined sequences it won in the round before: contig, start, end,
#name, source, strand, pieces; the pieces of a joined sequence are extracted from the genome and put together in
#genome order, minus strand reverse complemented; no flank). Match columns: HandRF.py (occupancy <minOcc> among the
#sequences spanning a column; ends with fewer than 0.1 of the median bases per match column are cut). Model: hmmbuild
#--hand, built as every AncientMode model.
#
#Usage: BuildModel.sh <Repeat> <round> <ladder.hmm> <set (.fa or .bed)> <genome.fa (indexed)> <out dir> <HandRF.py>
#                     <minOcc> [<dir of the repeat's model of the round before>]
#Writes <out dir>/<Repeat>/<Repeat>.hmm, .Consensus.fa, .stk, .aln.fa, .RFclean.aln.fa, .support.tsv and .cols.tsv (one
#line, ColumnStats.py, with the status as last column). If a step fails on the data (exit status 1 to 125) the repeat
#keeps the model of the round before (its folder is copied, with the status saying so); without one,
#<out dir>/<Repeat>.failed says which step failed. A step that was killed (out of memory or time: exit status over
#128, or a Python MemoryError) or that could not be run (126, 127) is not such a failure: the script stops with that
#status, so that the task fails and is run again with more memory, instead of keeping an older model without a word.
set -uo pipefail
n=$1; r=$2; Ladder=$3; Set=$4; Genome=$5; Out=$6; HandRF=$7; MinOcc=$8; Prev=${9:-}
S=$(dirname $(realpath $0))
TrimCov=0.1
W=build_work/${n}; mkdir -p ${W} ${Out}
L=$(awk '$1 == "LENG" {print $2; exit}' ${Ladder})

#A Python step: its exit status, or 137 (as if killed for memory) when it ended with a MemoryError
py() {
    python3 "$@" 2> ${W}/py.err; local rc=$?
    cat ${W}/py.err >&2
    if [ ${rc} -ne 0 ] && grep -q "MemoryError" ${W}/py.err;then rc=137; fi
    return ${rc}
}

build() {
    if [[ ${Set} == *.fa ]];then
        awk '/^>/ {i++; print ">q" i; next} {print}' ${Set} > ${W}/copies.fa || { Rc=$?; Step="reading the set"; return 1; }
        grep '>' ${Set} | awk '{print "q" NR "\t" substr($1, 2)}' > ${W}/names.tsv
    else
        awk -F'\t' -v OFS='\t' '{ k = split($7, a, ","); for (i = 1; i <= k; i++) { split(a[i], b, "-"); print $1, b[1], b[2], "q" FNR "_" i } }' ${Set} > ${W}/pieces.bed || { Rc=$?; Step="reading the set"; return 1; }
        bedtools getfasta -nameOnly -fi ${Genome} -bed ${W}/pieces.bed -fo ${W}/pieces.fa || { Rc=$?; Step="bedtools getfasta"; return 1; }
        py ${S}/JoinSequences.py ${W}/pieces.fa ${Set} ${W}/copies.fa || { Rc=$?; Step="joining the pieces"; return 1; }
        awk -F'\t' '{ c[$4]++; print "q" FNR "\t" $4 (c[$4] > 1 ? "_" c[$4] : "") }' ${Set} > ${W}/names.tsv
    fi
    Ns=$(grep -c '>' ${W}/copies.fa)
    [ ${Ns} -gt 0 ] || { Rc=$?; Step="reading the set (no sequence)"; return 1; }
    hmmalign --dna --trim --outformat Pfam ${Ladder} ${W}/copies.fa > ${W}/all.stk || { Rc=$?; Step="hmmalign"; return 1; }
    py ${S}/PrepColumns.py ${W}/all.stk ${W}/rows.fa ${W}/colmap.txt > ${W}/rows.txt || { Rc=$?; Step="reading the alignment"; return 1; }
    py ${HandRF} --input ${W}/rows.fa --output ${W}/${n} --minOcc ${MinOcc} --trimCoverage ${TrimCov} --name ${n} > ${W}/HandRF.log || { Rc=$?; Step="HandRF.py"; return 1; }
    hmmbuild --hand --dna --cpu 1 --informat stockholm --seed 1992 --fragthresh 1.0 --maxinsertlen 10 --eentexp -n ${n} ${W}/${n}.hmm ${W}/${n}.stk > /dev/null || { Rc=$?; Step="hmmbuild"; return 1; }
    hmmemit -c ${W}/${n}.hmm | sed "1s/.*/>${n}/" > ${W}/${n}.Consensus.fa || { Rc=$?; Step="hmmemit"; return 1; }
    [ -s ${W}/${n}.Consensus.fa ] || { Rc=$?; Step="hmmemit"; return 1; }
    py ${S}/ColumnStats.py ${n} ${r} ${W}/rows.fa ${W}/colmap.txt ${W}/${n} ${L} ${Ns} ${W}/${n}.Consensus.fa ${W}/names.tsv > ${W}/cols.tsv || { Rc=$?; Step="ColumnStats.py"; return 1; }
    return 0
}

Step=""; Rc=0
if build;then
    mkdir -p ${Out}/${n}
    cp ${W}/${n}.hmm ${W}/${n}.Consensus.fa ${W}/${n}.stk ${W}/${n}.aln.fa ${W}/${n}.RFclean.aln.fa ${W}/${n}.support.tsv ${Out}/${n}/ || exit 1
    printf "%s\tbuilt\n" "$(cat ${W}/cols.tsv)" > ${Out}/${n}/${n}.cols.tsv
elif [ ${Rc} -gt 128 ] || [ ${Rc} -eq 126 ] || [ ${Rc} -eq 127 ];then
    echo "${n}, round ${r}: ${Step} was killed or could not be run (exit status ${Rc}, ${Ns:-0} sequences in the set); the task fails" >&2
    exit ${Rc}
elif [ -n "${Prev}" ] && [ -s ${Prev}/${n}.hmm ];then
    echo "${n}, round ${r}: ${Step} failed; the model of the round before is kept"
    mkdir -p ${Out}/${n}
    cp ${Prev}/${n}.* ${Out}/${n}/ || exit 1
    awk -F'\t' -v OFS='\t' -v r=${r} -v why="${Step}" '{ $2 = r; $NF = "model of the round before (" why " failed)"; print }' ${Prev}/${n}.cols.tsv > ${Out}/${n}/${n}.cols.tsv
else
    echo "${n}, round ${r}: ${Step} failed; the repeat has no model in this round"
    printf "%s\t%s\t%s\n" ${n} ${r} "${Step}" > ${Out}/${n}.failed
fi
exit 0
