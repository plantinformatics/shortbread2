def tabixmaxsize = 530000000 //Current maximum chrom size used by Htslib tabix function during indexation

File mainlogpath=new File(params.runpath+"/Logs/05_VCF_STATS/") //Path to VCF log files
File maingatkpath=new File(params.runpath+"/GATK/") //Path to output of GATK
File veppath=new File(params.runpath+"/VEP/") //Path to output of Variant Effect Predictor
if(!mainlogpath.exists())
    mainlogpath.mkdirs()
if(!maingatkpath.exists())
    maingatkpath.mkdirs()

/*
    Join interval level vcf files to chromosome level and perform filtering on VCF file
*/

process GATHER_VCF {
    tag "${chrom}"
    label 'usescratch'
    //label "${params.gathervcfs}"
    label "verylarge"
    input:
        tuple val(chrom),path(vcfs),val(indextype)
        val refgenome
        val type
        path addedmetadata
    output:
        tuple val("${index}"),val("${genotypes}"),val("${chrom}"),val("${type}")
    script:
    outdir="${maingatkpath}/VCFs/"
    genotypes="${outdir}/${chrom}-${type}.vcf.gz"
    statsfile="${mainlogpath}/${chrom}-${type}.stats"
    index=indextype[0]
    """
    #!/bin/bash
    echo "Gathering files belonging to chromosome ${chrom} together" !
    mkdir -p ${outdir}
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


    # Conditional indexing (simplified)
    [[ "${index}" == "true" ]] && bcftools index -t "${genotypes}" || bcftools index -c "${genotypes}"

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


    [[ "${index}" == "true" ]] && bcftools index -t "${genotypes}" || bcftools index -c "${genotypes}"


    """
}

/*
Process to filter called variants
*/
process FILTER_VAR {

    tag "${genotypes.baseName}"

    label "small"
    label 'usescratch'

    input:
        val CR
        val MAF
        val AC
        val MQ
        val otherfilters
        tuple val(chrom),path(genotypes),val(index)
        val samplecount
        val keepmultiallelic
        val gatkreferencevcf
        val keepindels

    output:
        tuple val("${chrom}"),path("${genotypefilt}"),val("${index}")

    script:

    genotypefilt="${genotypes.toString().replace('.vcf.gz','-filtered_with-')}MAF_${MAF}-CR_${CR}-AC_${AC}.vcf.gz"

    """
    #!/bin/bash

    echo "Start filtering for ${genotypes} on ${CR}"

    bcftools index ${genotypes}

    record_count=\$(
        bcftools view -H ${genotypes} |
        wc -l
    )

    echo "Input VCF records: \${record_count}"

    if [[ "\${record_count}" -eq 0 ]]; then

        echo "Input VCF contains no records"
        echo "Skipping filtering and propagating empty VCF"

        cp ${genotypes} ${genotypefilt}

        if [[ -f "${genotypes}.csi" ]]; then
            cp "${genotypes}.csi" "${genotypefilt}.csi"
        elif [[ -f "${genotypes}.tbi" ]]; then
            cp "${genotypes}.tbi" "${genotypefilt}.tbi"
        else
            if [[ "${index}" == "true" ]]; then
                bcftools index -t ${genotypefilt}
            else
                bcftools index -c ${genotypefilt}
            fi
        fi

        echo "Empty VCF propagated unchanged"
        exit 0

    fi

    if [[ ${samplecount} -gt 1 ]];
    then

        CR_comp=${CR}

        if [[ ${CR} -gt 1 ]]
        then
            CR_comp=\$(echo "scale=10; ${CR}/100" | bc)
        fi

        referencevcfintersect=""

        #Filter final VCF file using filtering options provided by the user
        filt_snps="MAF>=${MAF} && CR>=\${CR_comp} && AC>=${AC} && MQ > ${MQ}"

        if [[ ! -z "${otherfilters}" ]];
        then
            filt_snps="\${filt_snps} && ${otherfilters}"
        fi

        #Split vcf to SNPs and INDELs
        bcftools filter -Ou -i "TYPE=='SNP'" ${genotypes} \\
        | bcftools view --threads ${task.cpus} -Oz9 -i "\${filt_snps}" -o snps-filtered.vcf.gz

        bcftools index snps-filtered.vcf.gz

        if [[ "${keepindels}" == "yes" ]];
        then

            filt_indels="CR>=\${CR_comp}"

            bcftools view \
                --threads ${task.cpus} \
                -Ou \
                -e "TYPE=='SNP'" \
                ${genotypes} \\
            | bcftools view \
                --threads ${task.cpus} \
                -Oz \
                -i "\${filt_indels}" \
                -o indels-filtered.vcf.gz

            bcftools index indels-filtered.vcf.gz

        fi

        cohortfiltered="${chrom}-genotypes-filtered.vcf.gz"
        cohort="${chrom}-genotypes-multi.vcf.gz"

        bcftools concat \
            -a \
            -d exact \
            --threads ${task.cpus} \
            -Ou \
            *-filtered.vcf.gz \\
        | bcftools sort \
            -Oz9 \
            -o \${cohort}

        bcftools index \${cohort}

        if [[ "${keepmultiallelic}" != "yes" ]];
        then

            bcftools view \
                --threads ${task.cpus} \
                -m 2 \
                -M 2 \
                -Oz9 \
                \${cohort} \
                -o \${cohortfiltered}

        else

            bcftools annotate \
                --set-id +'%CHROM\\_%POS\\_%REF\\_%ALT' \
                \${cohort} \
                -Oz9 \
                -o \${cohortfiltered}

        fi

        bcftools index \${cohortfiltered}

        #Retain all positions in reference vcf file
        if [[ -n "${gatkreferencevcf}" && -f "${gatkreferencevcf}" ]];
        then

            bcftools view \\
                -R "${gatkreferencevcf}" \\
                --threads "${task.cpus}" \\
                -Oz9 \\
                -o Positions_in_reference.vcf.gz \\
                "${genotypes}"

            bcftools index Positions_in_reference.vcf.gz

            bcftools concat \\
                -a \
                -d exact \\
                --threads "${task.cpus}" \\
                Positions_in_reference.vcf.gz \\
                "\${cohortfiltered}" \\
            | bcftools sort \
                -Oz9 \\
                -o "${genotypefilt}"

        else

            mv \${cohortfiltered} ${genotypefilt}

        fi

        if [[ "${index}" == "true" ]];
        then
            bcftools index -t ${genotypefilt}
        else
            bcftools index -c ${genotypefilt}
        fi

        echo "Filtering complete on ${chrom}"

    else

        echo "No filtering performed on the one sample"

    fi

    #cat .command.log >> "${mainlogpath}/FILTER_VAR.log"

    """
}

/*
Process to generate a list of variant positions without
Genotype information
*/
process GENERATE_VariantList{
    tag "${file(genotypes).baseName}"
    label "small"
    label 'usescratch'
    errorStrategy 'finish'
    input:
        val genotypes
    script:
    snplist = genotypes.name
        .replaceFirst(/\.vcf\.gz$/, '-List.vcf.gz')
    """
    #!/bin/bash
    echo Generating variant list for "${genotypes}.baseName"
    echo "Start generating SNP list for ${genotypes} before final step"
    bcftools view --threads ${task.cpus} -G -O z9 -o SNPlist.vcf.gz ${genotypes}
    rsync -rvP SNPlist.vcf.gz ${snplist}
    bcftools index ${snplist}
    """
}
process GENERATE_VARIANTGRAPH
{
    tag "${chrom}"
    label 'usescratch'
    input:
        tuple val(index),val(genotypes),val(chrom),val(type)
    output:
        val "${output}"
    script:
    File output=new File(params.runpath+"/Variant_Graphs/${chrom}/${type}/")
    if(!output.exists())
        output.mkdirs()
    """
    #!/bin/bash
    chromfasta="${chrom}.fasta"
    samtools faidx ${params.refgenome} ${chrom}>\${chromfasta}
    samtools faidx \${chromfasta}
    module load shifter
    shifter --image=donchbio/variantstore /opt/variantstore/variantstore construct \\
    -r \${chromfasta} \\
    -v ${genotypes} \\
    -p ${output}
    """
}


process VariantEffect
{
       input:
        path genotypes
        val species
       output:
       vep="${veppath}/${genotypes.replaceAll('.vcf.gz','_VEP.vcf')}"
       script:
       """
        vep -i input.txt -o output.txt --species triticum_aestivum --database --genomes
       """
}
