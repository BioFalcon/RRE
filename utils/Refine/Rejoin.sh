#!/bin/bash
#Refinement (AncientMode), between the genome search with the ladder models and the joined sequences: ladder models
#that went around a circular element (an LTR seed whose two arms are the two ends of the same internal region) are
#re-joined (LadderRejoin.py: the trigger from the hits of the ladder model, the joint from its self-alignment).
#A re-joined ladder gets a new model (hmmbuild --hand, built as every AncientMode model), which replaces its ladder
#model from here on; the genome has to be searched again with it. Every other ladder model and its hits are passed on
#unchanged.
#
#Usage: Rejoin.sh <dir with <Repeat>.tbl.gz> <dir with <Repeat>.hmm> <dir with <Repeat>.stk> <max E-value>
#                 <rejoin 0|1> <min share> <min pairs>
#Writes, in the current directory:
#  ladders/<Repeat>.hmm              every ladder model, the re-joined ones in their new order
#  tbl/<Repeat>.tbl.gz               the hits of every ladder model that was not re-joined
#  search/<Repeat>.hmm               the re-joined ladder models: to search the genome with
#  rejoined/<Repeat>.rejoined.stk    their alignments, and .rejoined.hmm
#  rejoin.tsv                        one line per ladder model (LadderRejoin.py)
set -uo pipefail
Tables=$1; Ladders=$2; Alns=$3; MaxE=$4; Rejoin=$5; MinShare=$6; MinPairs=$7
S=$(dirname $(realpath $0))
mkdir -p ladders tbl search rejoined
python3 ${S}/LadderRejoin.py --header > rejoin.tsv || exit 1
N=0
#A ladder model whose test or new model fails is kept as it is: the step never stops a run
for h in $(ls ${Ladders}/*.hmm | sort -V);do
    n=$(basename ${h} .hmm)
    Status=""
    if [ ${Rejoin} != 0 ] && [ -s ${Alns}/${n}.stk ];then
        if Line=$(python3 ${S}/LadderRejoin.py --stk ${Alns}/${n}.stk --hmm ${h} --hits ${Tables}/${n}.tbl.gz --name ${n} --out rejoined/${n}.rejoined \
                      --maxE ${MaxE} --minShare ${MinShare} --minPairs ${MinPairs});then
            Status=$(echo "${Line}" | awk -F'\t' '{print $NF}')
            if [ "${Status}" == "ladder re-joined" ] && ! hmmbuild --hand --dna --cpu 1 --informat stockholm --seed 1992 --fragthresh 1.0 --maxinsertlen 10 --eentexp \
                    -n ${n} rejoined/${n}.rejoined.hmm rejoined/${n}.rejoined.stk > /dev/null;then
                echo "WARNING: hmmbuild failed for the re-joined ladder of ${n}: ladder kept"
                Status="ladder kept: the re-joined model could not be built"
                Line=$(echo "${Line}" | awk -F'\t' -v s="${Status}" 'BEGIN {OFS = "\t"} {$NF = s; print}')
                rm -f rejoined/${n}.rejoined.hmm rejoined/${n}.rejoined.stk
            fi
        else
            echo "WARNING: LadderRejoin.py failed for ${n}: ladder kept"
            Line=$(awk -v n=${n} -v c=$(head -1 rejoin.tsv | awk -F'\t' '{print NF}') 'BEGIN {printf "%s", n; for (i = 2; i < c; i++) printf "\tNA"; print "\tnot tested: LadderRejoin.py failed"}')
            rm -f rejoined/${n}.rejoined.stk
        fi
        echo "${Line}" >> rejoin.tsv
    fi
    if [ "${Status}" == "ladder re-joined" ];then
        cp rejoined/${n}.rejoined.hmm ladders/${n}.hmm || exit 1
        cp rejoined/${n}.rejoined.hmm search/${n}.hmm || exit 1
        N=$(( N + 1 ))
        echo "${n}: ladder re-joined, $(awk '$1 == "LENG" {print $2; exit}' ${h}) -> $(awk '$1 == "LENG" {print $2; exit}' ladders/${n}.hmm) positions"
    else
        cp ${h} ladders/${n}.hmm || exit 1
        if [ -e ${Tables}/${n}.tbl.gz ];then cp ${Tables}/${n}.tbl.gz tbl/${n}.tbl.gz || exit 1; fi
    fi
done
echo "$(ls ladders/*.hmm | wc -l) ladder models, ${N} re-joined"
