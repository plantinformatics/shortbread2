def tabixmaxsize = 530000000 //Current maximum chrom size used by Htslib tabix function during indexation


File mainlogpath = new File(params.runpath + "/Logs/04_mpileup/") //Path to mpileup log files
File mainmpileuppath=new File(params.runpath+"/mpileup/") //Path to output of mpileup
File veppath=new File(params.runpath+"/VEP/") //Path to output of Variant Effect Predictor

def bamoutspath="${launchDir}/Alignments/mpileup/"
if(params.keepbams)
{
    bamoutspath=params.runpath+"/Alignments/mpileup/"
}

if(!mainlogpath.exists())
    mainlogpath.mkdirs()
if(!mainmpileuppath.exists())
    mainmpileuppath.mkdirs()

process RUN_GENOTYPE_MPILEUP {

    tag "${intervalname}"

    label "${params.mpileupmulti}"
    label 'usescratch'
    label 'BCFTOOLS'

    input:
        val(intervals)
        path(alignments)
        path(alignmentsIndexes)
        path refgenome
        val otheroptions
        val maxchromsize
        val allele
        val Minmapquality
        val Minbasequality
        val readdepthminimum
        val mpileupothersettings

        val(useTargetPositions)
        path(targetPositions)

    output:
        tuple val("${chrom}"),
              path("${outputfile}"),
              path("${outputfileidx}"),
              val("${indexAvailable}")

    script:

        def maxchromsizeconverted = maxchromsize
            .toString()
            .replaceAll(',', '')
            .trim()
            .toLong()

        indexAvailable = maxchromsizeconverted < tabixmaxsize

        intervalname = intervals
            .toString()
            .replaceAll(':|-|__', '_')

        chrom = intervals
            .toString()
            .split(':')[0]

        outputfile = "${intervalname}.vcf.gz"
        outputfileidx = "${outputfile}.csi"

        mpileupLogPath = "${mainlogpath}/c_GENOTYPE_MPILEUP/"

        bamListArguments = alignments
            .collect { bam -> "\"${bam.toString()}\"" }
            .join(' ')

        if (alignments.size() != alignmentsIndexes.size()) {
            error """
            BAM/index count mismatch for interval ${intervals}:
              BAM files: ${alignments.size()}
              indexes:   ${alignmentsIndexes.size()}
            """.stripIndent()
        }

        """
        #!/bin/bash
        set -euo pipefail

        mkdir -p "${mpileupLogPath}"

        exec > >(tee -i genotype.log) 2>&1

        echo "Starting joint bcftools calling"
        echo "Interval: ${intervals}"
        echo "Chromosome: ${chrom}"
        echo "Target mode: ${useTargetPositions}"

        intervalvcf="${intervals}"

        printf '%s\\n' ${bamListArguments} > bam_files.list

        num_bams=\$(
            grep -cve '^[[:space:]]*\$' bam_files.list
        )

        if [[ "\${num_bams}" -eq 0 ]]; then
            echo "ERROR: no BAM files were supplied"
            exit 1
        fi

        requested_open_file_limit=\$((num_bams * 2))
        hard_open_file_limit=\$(ulimit -Hn)

        if [[ "\${hard_open_file_limit}" == "unlimited" ]]; then

            ulimit -Sn "\${requested_open_file_limit}"

        elif [[ "\${requested_open_file_limit}" -le "\${hard_open_file_limit}" ]]; then

            ulimit -Sn "\${requested_open_file_limit}"

        else

            echo "WARNING: requested open-file limit \${requested_open_file_limit} exceeds hard limit \${hard_open_file_limit}"
            echo "Using hard open-file limit: \${hard_open_file_limit}"

            ulimit -Sn "\${hard_open_file_limit}"

        fi

        echo "Number of BAMs: \${num_bams}"
        echo "Requested open-file soft limit: \${requested_open_file_limit}"
        echo "Open-file soft limit: \$(ulimit -Sn)"
        echo "Open-file hard limit: \$(ulimit -Hn)"

        # ------------------------------------------------------------
        # Prepare interval-specific target VCF
        # ------------------------------------------------------------

        target_records=0

        if [[ "${useTargetPositions}" != "NO" ]]; then

            echo "Checking target VCF index"

            if [[ ! -f "${targetPositions}.csi" ]]; then

                bcftools index \
                    --force \
                    -c \
                    "${targetPositions}"

            fi

            target_records=\$(
                bcftools view \
                    -H \
                    -r "\${intervalvcf}" \
                    "${targetPositions}" |
                wc -l
            )

            echo "Target records in interval: \${target_records}"

            if [[ "\${target_records}" -gt 0 ]]; then

                bcftools view \
                    -r "\${intervalvcf}" \
                    -Oz \
                    -o interval_targets.vcf.gz \
                    "${targetPositions}"

                bcftools index \
                    --force \
                    -c \
                    interval_targets.vcf.gz

                missing_target_alts=\$(
                    bcftools query \
                        -f '%ALT\\n' \
                        interval_targets.vcf.gz |
                    awk '
                        \$1 == "." {
                            count++
                        }

                        END {
                            print count + 0
                        }
                    '
                )

                if [[ "\${missing_target_alts}" -gt 0 ]]; then

                    echo "ERROR: \${missing_target_alts} target records have ALT=."
                    echo "Every target record must define at least one ALT allele"

                    bcftools query \
                        -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n' \
                        interval_targets.vcf.gz |
                    awk -F'\\t' '
                        \$5 == "." {
                            print
                        }
                    ' |
                    head -20

                    exit 1

                fi

            fi

        fi

        # ------------------------------------------------------------
        # Discovery calling
        # ------------------------------------------------------------

        run_discovery_call() {

            echo "Running discovery call"

            bcftools mpileup \
                ${mpileupothersettings} \
                --threads ${task.cpus} \
                -Ou \
                -f "${refgenome}" \
                --min-BQ ${Minbasequality} \
                --min-MQ ${Minmapquality} \
                --bam-list bam_files.list \
                --annotate FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR \
                -r "\${intervalvcf}" \
            | bcftools call \
                --threads ${task.cpus} \
                -m \
                -v \
                -Ou \
            | bcftools +setGT \
                -Ou \
                -- -t q -n . -i 'FMT/DP<${readdepthminimum}' \
            | bcftools view \
                --threads ${task.cpus} \
                -v snps,indels,mnps \
                -Ou \
            | bcftools +fill-tags \
                -Ou \
                -- -t 'AC_Hom,AC_Het,AC_Hemi,MAF,F_MISSING,NS,TYPE,CR:1=1-F_MISSING' \
            | bcftools +tag2tag \
                -Ou \
                -- -r --PL-to-GL \
            | bcftools annotate \
                --threads ${task.cpus} \
                --set-id '%CHROM\\_%POS\\_%REF\\_%FIRST_ALT' \
                -Oz \
                -o discovery.vcf.gz

            bcftools view \
                -h \
                discovery.vcf.gz \
                > /dev/null

            echo "Discovery call complete"

        }

        # ------------------------------------------------------------
        # Construct target/discovery ALT union
        # ------------------------------------------------------------

        build_union_target_alleles() {

            echo "Building union of target and discovered alleles"

            # Preserve the target records first. This means supplied target
            # ALT ordering remains stable, with novel discovery alleles appended.
            bcftools query \
                -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' \
                interval_targets.vcf.gz \
                > target_alleles.tsv

            # Select discovery records at target coordinates. The target VCF is
            # used as a regions file here, so matching is positional rather than
            # requiring an identical ALT definition.
            bcftools view \
                -R interval_targets.vcf.gz \
                discovery.vcf.gz \
                -Ou \
            | bcftools query \
                -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' \
                > discovered_target_alleles.tsv

            discovered_target_records=\$(
                wc -l < discovered_target_alleles.tsv
            )

            echo "Discovery records at target positions: \${discovered_target_records}"

            cat \
                target_alleles.tsv \
                discovered_target_alleles.tsv \
                > combined_target_alleles.tsv

            # One allele entry is generated per CHROM/POS/REF combination.
            #
            # Target rows occur first, so target ALT alleles retain their original
            # order. Previously unseen discovery alleles are appended afterward.
            #
            # Different REF representations at the same coordinate remain separate.
            awk -F'\\t' '
                BEGIN {
                    OFS = "\\t"
                }

                {
                    key = \$1 SUBSEP \$2 SUBSEP \$3

                    if (!(key in key_seen)) {
                        key_seen[key] = 1
                        key_order[++number_of_keys] = key
                        key_chrom[key] = \$1
                        key_pos[key] = \$2
                        key_ref[key] = \$3
                    }

                    number_of_alts = split(\$4, alt_values, ",")

                    for (i = 1; i <= number_of_alts; i++) {

                        alt = alt_values[i]

                        if (alt == "" || alt == "." || alt == key_ref[key]) {
                            continue
                        }

                        allele_key = key SUBSEP alt

                        if (!(allele_key in allele_seen)) {

                            allele_seen[allele_key] = 1

                            if (key_alts[key] == "") {
                                key_alts[key] = alt
                            } else {
                                key_alts[key] = key_alts[key] "," alt
                            }

                        }

                    }

                }

                END {

                    for (i = 1; i <= number_of_keys; i++) {

                        key = key_order[i]

                        if (key_alts[key] != "") {
                            print key_chrom[key], key_pos[key], key_ref[key] "," key_alts[key]
                        }

                    }

                }
            ' combined_target_alleles.tsv \
            > union_target_alleles.tsv

            union_target_records=\$(
                wc -l < union_target_alleles.tsv
            )

            echo "Union target allele records: \${union_target_records}"

            if [[ "\${union_target_records}" -eq 0 ]]; then

                echo "ERROR: no constrained allele records were generated"
                exit 1

            fi

            bgzip \
                -c \
                union_target_alleles.tsv \
                > union_target_alleles.tsv.gz

            tabix \
                -f \
                -C \
                -s 1 \
                -b 2 \
                -e 2 \
                union_target_alleles.tsv.gz

            echo "Union target allele definitions:"

            zcat union_target_alleles.tsv.gz |
            head -20

        }

        # ------------------------------------------------------------
        # Target-constrained calling
        # ------------------------------------------------------------

        run_target_call() {

            echo "Running target-constrained call"

            bcftools mpileup \
                ${mpileupothersettings} \
                --threads ${task.cpus} \
                -Ou \
                -f "${refgenome}" \
                --min-BQ ${Minbasequality} \
                --min-MQ ${Minmapquality} \
                --bam-list bam_files.list \
                --annotate FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR \
                -r "\${intervalvcf}" \
                -T interval_targets.vcf.gz \
            | bcftools call \
                --threads ${task.cpus} \
                -m \
                -A \
                -C alleles \
                -T union_target_alleles.tsv.gz \
                -Ou \
            | bcftools +setGT \
                -Ou \
                -- -t q -n . -i 'FMT/DP<${readdepthminimum}' \
            | bcftools +fill-tags \
                -Ou \
                -- -t 'AC_Hom,AC_Het,AC_Hemi,MAF,F_MISSING,NS,TYPE,CR:1=1-F_MISSING' \
            | bcftools +tag2tag \
                -Ou \
                -- -r --PL-to-GL \
            | bcftools annotate \
                --threads ${task.cpus} \
                --set-id '%CHROM\\_%POS\\_%REF\\_%FIRST_ALT' \
                -Oz \
                -o targets.vcf.gz

            bcftools view \
                -h \
                targets.vcf.gz \
                > /dev/null

            called_target_records=\$(
                bcftools view \
                    -H \
                    targets.vcf.gz |
                wc -l
            )

            multiallelic_target_records=\$(
                bcftools query \
                    -f '%ALT\\n' \
                    targets.vcf.gz |
                awk '
                    /,/ {
                        count++
                    }

                    END {
                        print count + 0
                    }
                '
            )

            missing_output_target_alts=\$(
                bcftools query \
                    -f '%ALT\\n' \
                    targets.vcf.gz |
                awk '
                    \$1 == "." {
                        count++
                    }

                    END {
                        print count + 0
                    }
                '
            )

            echo "Input target records: \${target_records}"
            echo "Union allele records: \${union_target_records}"
            echo "Called target records: \${called_target_records}"
            echo "Multiallelic called target records: \${multiallelic_target_records}"

            if [[ "\${missing_output_target_alts}" -gt 0 ]]; then

                echo "ERROR: target calling produced \${missing_output_target_alts} records with ALT=."

                bcftools query \
                    -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n' \
                    targets.vcf.gz |
                awk -F'\\t' '
                    \$5 == "." {
                        print
                    }
                ' |
                head -20

                exit 1

            fi

            if bcftools view -h targets.vcf.gz |
            grep -q '^##INFO=<ID=MQ,'; then

                echo "INFO/MQ is present in target-call output"

            else

                echo "WARNING: INFO/MQ is absent from target-call output"

            fi

            echo "Target-constrained call complete"

        }

        # ------------------------------------------------------------
        # Remove target coordinates from discovery
        # ------------------------------------------------------------

        remove_target_positions_from_discovery() {

            echo "Removing target positions from discovery output"

            # The complement is positional. All discovery records at a requested
            # target coordinate are removed, regardless of their ALT definition.
            # Their target and newly discovered alleles are represented by the
            # constrained target call built from the union allele file.
            bcftools view \
                -T ^interval_targets.vcf.gz \
                -Oz \
                -o discovery.non_target.vcf.gz \
                discovery.vcf.gz

            bcftools view \
                -h \
                discovery.non_target.vcf.gz \
                > /dev/null

            bcftools index \
                --force \
                -c \
                discovery.non_target.vcf.gz

            non_target_discovery_records=\$(
                bcftools view \
                    -H \
                    discovery.non_target.vcf.gz |
                wc -l
            )

            echo "Discovery records after target removal: \${non_target_discovery_records}"

        }

        # ------------------------------------------------------------
        # Empty VCF creation
        # ------------------------------------------------------------

        create_empty_vcf() {

            echo "Creating empty VCF for interval with no target positions"

            sample_columns=\$(
                while read -r bam; do

                    samtools view -H "\${bam}" |
                    awk -F'\\t' '
                        /^@RG/ {
                            for (i = 1; i <= NF; i++) {
                                if (\$i ~ /^SM:/) {
                                    sub(/^SM:/, "", \$i)
                                    print \$i
                                    exit
                                }
                            }
                        }
                    '

                done < bam_files.list |
                paste -sd \$'\\t' -
            )

            if [[ -z "\${sample_columns}" ]]; then
                echo "ERROR: no sample names could be extracted from BAM read groups"
                exit 1
            fi

            cat > empty.vcf <<EOF
        ##fileformat=VCFv4.2
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	\${sample_columns}
        EOF

            bgzip \
                -c \
                empty.vcf \
                > "${outputfile}"

            bcftools view \
                -h \
                "${outputfile}" \
                > /dev/null

            echo "Empty VCF created"

        }

        # ------------------------------------------------------------
        # Select calling mode
        # ------------------------------------------------------------

        case "${useTargetPositions}" in

            NO)

                run_discovery_call

                mv \
                    discovery.vcf.gz \
                    "${outputfile}"

                ;;

            ONLY)

                if [[ "\${target_records}" -eq 0 ]]; then

                    echo "No target positions present in interval"

                    create_empty_vcf

                else

                    # ONLY has no separate discovery output to union with.
                    # The supplied target ALT definitions are therefore used.
                    echo "Creating target allele definition for ONLY mode"

                    bcftools query \
                        -f '%CHROM\\t%POS\\t%REF,%ALT\\n' \
                        interval_targets.vcf.gz \
                    > union_target_alleles.tsv

                    union_target_records=\$(
                        wc -l < union_target_alleles.tsv
                    )

                    bgzip \
                        -c \
                        union_target_alleles.tsv \
                        > union_target_alleles.tsv.gz

                    tabix \
                        -f \
                        -C \
                        -s 1 \
                        -b 2 \
                        -e 2 \
                        union_target_alleles.tsv.gz

                    echo "Union target allele records: \${union_target_records}"

                    run_target_call

                    mv \
                        targets.vcf.gz \
                        "${outputfile}"

                fi

                ;;

            INCLUDE)

                run_discovery_call

                if [[ "\${target_records}" -eq 0 ]]; then

                    echo "No target positions present in interval"

                    mv \
                        discovery.vcf.gz \
                        "${outputfile}"

                else

                    bcftools index \
                        --force \
                        -c \
                        discovery.vcf.gz

                    build_union_target_alleles

                    run_target_call

                    remove_target_positions_from_discovery

                    bcftools index \
                        --force \
                        -c \
                        targets.vcf.gz

                    echo "Concatenating non-target discovery and target calls"

                    bcftools concat \
                        -a \
                        --threads ${task.cpus} \
                        discovery.non_target.vcf.gz \
                        targets.vcf.gz \
                        -Ou \
                    | bcftools sort \
                        -Oz \
                        -o "${outputfile}"

                fi

                ;;

            *)

                echo "ERROR: unknown mode ${useTargetPositions}"
                exit 1

                ;;

        esac

        # ------------------------------------------------------------
        # Validate and index final output
        # ------------------------------------------------------------

        bcftools view \
            -h \
            "${outputfile}" \
            > /dev/null

        bcftools index \
            --force \
            -c \
            --threads ${task.cpus} \
            "${outputfile}"

        final_sample_count=\$(
            bcftools query \
                -l \
                "${outputfile}" |
            wc -l
        )

        final_record_count=\$(
            bcftools index \
                -n \
                "${outputfile}"
        )

        echo "Final sample count: \${final_sample_count}"
        echo "Number of variant records: \${final_record_count}"

        if [[ "\${final_sample_count}" -ne "\${num_bams}" ]]; then

            echo "ERROR: VCF sample count does not match BAM count"
            echo "BAM count: \${num_bams}"
            echo "VCF sample count: \${final_sample_count}"

            exit 2

        fi

        rsync \
            -rvP \
            genotype.log \
            "${mpileupLogPath}/${intervalname}.log"

        echo "Joint calling for ${intervals} complete"
        """
}


process GATHER_VCF_MPILEUP {
    tag "${chrom}"
    label 'usescratch'
    //label "${params.gathervcfs}"
    label "verylarge"
    publishDir "${mainmpileuppath}/VCFs/", mode: 'copy', overwrite: true
    input:
        tuple val(chrom),path(vcfs),val(indextype)
        val refgenome
        val type
        path addedmetadata
    output:
        tuple val("${index}"),path("${genotypes}"),val("${chrom}"),val("${type}")
    script:
    genotypes="${chrom}-${type}.vcf.gz"
    statsfile="${mainlogpath}/${chrom}-${type}.stats"
    index=indextype[0]
    """
    #!/bin/bash
    echo "Gathering files belonging to chromosome ${chrom} together" !
    ls *.vcf.gz| split -l 100 - subset_vcfs
    for i in subset_vcfs*;
    do
    {
        vcfs_i=\$(cat \$i | tr '\\n' ' ')
        bcftools concat --threads $task.cpus --output-type v \${vcfs_i} \\
        |bcftools sort --output \${i}.vcf.gz
        bcftools index -c \${i}.vcf.gz
    }
    done

    #Combine the subsets and sort/index in one step
    bcftools concat --threads $task.cpus --output-type v subset_vcfs*.vcf.gz \\
    |bcftools sort -Oz9 -o "${genotypes}"
    bcftools stats --threads ${task.cpus} "${genotypes}" > "${statsfile}"


    vcftools --gzvcf ${genotypes} --missing-indv --out ${genotypes}
    #Plot missing genotypes

    #cat .command.log >> "${mainlogpath}/GATHER_VCF.log"
    bcftools view --header-only ${genotypes} > fileheaderinfo.txt
    
    gawk '
    FNR == NR {

        # Store assembly line
        if (\$0 ~ /^##assembly=/) {
            assembly = \$0
        }

        # Store genome_url line
        if (\$0 ~ /^##genome_url/) {
            genome_url = \$0
        }

        # Start capturing metadata chunk
        if (\$0 ~ /##Shortbread2_analysis_start_date:/) {
            in_chunk = 1
        }

        # Store chunk lines, including start and end lines
        if (in_chunk) {
            chunk[++chunk_n] = \$0
        }

        # Stop capturing after Variant_call_method line
        if (\$0 ~ /##Shortbread2_variant_call_method:/) {
            in_chunk = 0
        }

        # Store contig-specific extra metadata from file2
        if (match(\$0, /^##contig=<ID=([^,>]+)/, m)) {
            id = m[1]

            if (match(\$0, /,species.*>/)) {
                contig_extra[id] = substr(\$0, RSTART, RLENGTH)
            }
        }

        next
    }


    # Insert metadata chunk below ##fileformat= as key word find
    /^##fileformat=/ {
        print

        for (i = 1; i <= chunk_n; i++) {
            print chunk[i]
        }

        next
    }

    # Insert assembly and genome_url below ##reference= as key word find
    /^##reference=/ {
        print

        if (assembly != "") {
            print assembly
        }

        if (genome_url != "") {
            print genome_url
        }

        next
    }

    # Update matching contig lines while preserving the length already reported so it remains the correct length in case of edge cases
    /^##contig=<ID=/ {

        if (match(\$0, /^##contig=<ID=([^,>]+)/, m)) {
            id = m[1]

            if (id in contig_extra) {
                line = \$0

                # Remove closing > from file1 contig line before appending metadata
                sub(/>\$/, "", line)

                print line contig_extra[id]
                next
            }
        }
    }

    {
        print
    }
    ' ${addedmetadata} fileheaderinfo.txt > updated_header.txt


    bcftools reheader -h updated_header.txt -o ${genotypes}.TMP ${genotypes} && mv "${genotypes}.TMP" "${genotypes}"

    # Recreate the index after reheadering so it matches the final VCF bytes.
    [[ "${index}" == "true" ]] && bcftools index -f -t "${genotypes}" || bcftools index -f -c "${genotypes}"
    """
}