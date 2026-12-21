process searchSeeds {
    label "HMMER_Run"

    input:
    file(HMMDB)
    file(HMM_Models)

    output:
    path("${HMM_Models}.Filtered.tblout")

    script:
    """
    #Run nhmmer
    nhmmer \\
        --cpu ${task.cpus} \\
        --tblout ${HMM_Models}.tblout \\
        --notextw \\
        --noali \\
        --seed 1992 \\
        ${HMM_Models} \\
        HMMDB_Genome

    #Remove headers and change whitespace to tab
    sed -i '/^#/d;s/\\s\\{1,\\}/\\t/g' ${HMM_Models}.tblout

    #Filter Results
    awk ' \$13 <= ${params.hmmEValue} {print}' ${HMM_Models}.tblout > ${HMM_Models}.Filtered.tblout
    """
}

process importSeedHits {
    label "HMMSelection"

    input:
    file(Hits)
    file(Models)

    output:
    path("HMMER_Results.Imported.txt")

    script:
    """
    #Hits given with --hmmResults: a raw nhmmer --tblout, or the hit table of an earlier RRE run.
    #Cleaned as searchSeeds cleans its own (no comment lines, tab-separated, E-value <= hmmEValue),
    #keeping only the hits of families that are in the seed alignment (their models' NAME)
    grep "^NAME" ${Models} | awk '{print \$2}' > Families.txt
    sed '/^#/d;s/\\s\\{1,\\}/\\t/g' ${Hits} | \\
        awk -v MaxE=${params.hmmEValue} -F'\\t' '
            NR==FNR { Fam[\$1]; next }
            NF < 13 { next }
            !(\$3 in Fam) { Other[\$3]++; next }
            \$13 <= MaxE { print; Kept[\$3]++ }
            END {
                n = 0; for (f in Other) n++
                if (n) printf "Hits of %d queries not in the seed alignment were skipped\\n", n > "/dev/stderr"
                for (f in Kept) printf "%s: %d hits with E-value <= %s\\n", f, Kept[f], MaxE > "/dev/stderr"
            }' Families.txt - > HMMER_Results.Imported.txt

    [ -s HMMER_Results.Imported.txt ] || { echo "ERROR: ${Hits} has no hits with E-value <= ${params.hmmEValue} of the families in the seed alignment" >&2; exit 1; }
    """
}