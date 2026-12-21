process selectFamilies{
    label "HMMSelection"

    input:
    file(HMMOutput)

    output:
    file("02_Selection.txt")

    script:
    """
    #Select those copies that have at least 10 hits (sorted: the hits of a family need not be together)
    cut -f3 ${HMMOutput} | \\
    sort | \\
    uniq -c | \\
    sed 's/^\\s\\{1,\\}//;s/\\s\\{1,\\}/\\t/' | \\
    awk '\$1 >= 10 { print \$2}' > 02_Selection.txt
    """
}