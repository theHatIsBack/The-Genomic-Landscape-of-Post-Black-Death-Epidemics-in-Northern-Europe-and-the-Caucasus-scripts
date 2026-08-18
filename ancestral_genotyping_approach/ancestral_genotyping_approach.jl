################################################################################
#
# ancestral_genotyping_approach
# Pestis project 
# Cameron Ferguson, 28-05-2026
#
################################################################################

############################ setting up the session ############################

#setting the working enviroment 
#cd("/Users/cameronferguson/Documents/GitHub/salmonella_aDNA_project_scripts/core_alignment_consensus") #local enviroment for testing 
cd("/RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/ancestral_genotyping_approach") #directory on workstation  

#activate dir
using Pkg
Pkg.activate(".")

#importing the libraries that we will need for the pipeline
using ProgressMeter
using Base.Threads
using Statistics
using DataFrames
using StatsBase
using ArgParse
using Random
using FASTX
using CSV

#setting a random seed for repoducability 
Random.seed!(42)


####### making a basic CLI to allow parsing info from submission script #######

function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table s begin
        "--input_table", "-i"
            help = "MSA file containing info for consensus fasta"
            arg_type = String
            #required = true
        "--output_dir", "-o"
            help = "filepath defining the output directory. defualt is '.' "
            arg_type = String
            default = "./"
        "--SNP_table", "-S"
            help = "filepath defining the location of the file that contains the SNP table"
            arg_type = String
            #defualt = "NA"
        "--positions_to_mask", "-p"
            help = "filepath defining the location of the file to use for masking"
            arg_type = String
            #defualt = "NA"
        "--reference_fasta", "-r"
            help = "text string to be used for the header of the fasta, use _ rather then spaces"
            arg_type = String
            #default = "consensus_fasta"

    end

    return parse_args(s)
end


############################ defining pipeline steps ###########################

#running pileup 
function pileup(;table::DataFrameRow, min_base_quality::Int64 = 20, min_map_quality::Int64 = 25, outpath::String, ref::String)
    #defining the command to run the mpileup command 
    command = pipeline(`samtools mpileup -q $(min_map_quality) \
                                 $(table.bam_file) \
                                 --min-BQ $(min_base_quality)\
                                 --ignore-RG \
                                 --no-BAQ \
                                 -a \
                                 -f $(ref)`, 
                        stdout = "$(outpath)/$(table.Genome_ID).pileup",
                        stderr = "$(outpath)/$(table.Genome_ID).pileup.errs.txt")


    #if the file hasn't been generated attempt and use a try-catch block to catch any errors 
    if isfile("$outpath/$(table.Genome_ID).pileup") == false    
        try
            run(command)

        catch exception
            println("\n \t * problem encountered while generating pileup file: \n \t \t + Genome ID - $(table.Genome_ID) \n \n \t Exception: $exception")
        
        end
    end
end

#SNP filtering steps
function pileup_filtering(;table::DataFrameRow, baseDir::String, SD_number::Int64 = 2, homo_min_freq::Float64 = 0.9, hetero_min_freq::Float64 = 0.1, pos_to_mask::String = "NA", outpath::String)
    #defining a try catch block to haddle any errors    
    try
        #defining a Dict to hold all of the IUPAC codes
        IUPAC_codes = Dict("A" => "a", "T" => "t", "G" => "g", "C" => "c",
                                           "AG" => "R", "GA" => "R",
                                           "CT" => "Y", "TC" => "Y",
                                           "GC" => "S", "CG" => "S",
                                           "AT" => "W", "TA" => "W",
                                           "GT" => "K", "TG" => "K",
                                           "AC" => "M", "CA" => "M",
                                           "CGT" => "B", "CTG" => "B", "GCT" => "B", "GTC" => "B", "TCG" => "B", "TGC" => "B",
                                           "AGT" => "D", "ATG" => "D", "GAT" => "D", "GTA" => "D", "TAG" => "D", "TGA" => "D",
                                           "ACT" => "H", "ATC" => "H", "CAT" => "H", "CTA" => "H", "TAC" => "H", "TCA" => "H",
                                           "ACG" => "V", "AGC" => "V", "CAG" => "V", "CGA" => "V", "GAC" => "V", "GCA" => "V",
                                           "ATCG" => "N", "AGTC" => "N", "AGCT" => "N", "ACTG" => "N", "ACGT" => "N", "TACG" => "N",
                                           "TAGC" => "N", "TGAC" => "N", "TGCA" => "N", "TCAG" => "N", "TCGA" => "N", "GATC" => "N",
                                           "GACT" => "N", "GTAC" => "N", "GTCA" => "N", "GCAT" => "N", "GCTA" => "N", "CATG" => "N", 
                                           "CAGT" => "N", "CTAG" => "N", "CTGA" => "N", "ATGC" => "N", "CGAT" => "N", "CGTA" => "N")
        
        #defining an output table for indels
        indels_to_process = DataFrame(reshape([], 0, 8), ["ID", "Pos", "Ref", "Depth", "Bases", "Phred_quality", "coverage_z_scores", "Alt"])

        #importing pileup file
        SNP_calls = DataFrame(CSV.File("$(baseDir)/pileup_files/$(table.Genome_ID).pileup", 
                                       delim = "\t", 
                                       header = false))

        ### looking for areas where random short reads have aligned
        #calculating the mean coverage
        mean_coverage = mean(SNP_calls.Column4)

        #calculating 1 standard deviation 
        SD = std(SNP_calls.Column4)

        #calculating the z scores 
        SNP_calls.coverage_z_scores = zscore(SNP_calls.Column4, mean_coverage, SD)

        #calculating min threshold zscore
        min_threshold = ((5 - mean_coverage) / SD)

        #calculating min threshold zscore for indels
        alt_min_threshold = (((mean_coverage / 2) - mean_coverage) / SD)

        #removing sites with a coverage more then a user specified amout over the mean
        filter!(:coverage_z_scores => n -> n < SD_number, SNP_calls);

        #deffining the pattern to look for indels
        pattern = r"([\+\-])(\d+)([ACGTN]+)"

        #applying aDNA specific filters
        if table.ancient_sample == true
            ### removing SNPs that dont have a min depth of 3
            filter!(:Column4 => n -> n >= 1, SNP_calls);

            ### calling SNPS and looking for potential aDNA damage 
            #generating a new col to store the calls
            SNP_calls.Alt = repeat(["0"], length(SNP_calls.Column4));

            #looping through eachrow of the table 
            for x in eachrow(SNP_calls)
                #creating a copy of the calls to manipulate
                calls = x.Column5

                #replacing any ref call with the ref nucleotide
                calls = replace(calls, r"[,.]" => x.Column3)

                #removing addintonal characters
                calls = replace(calls, r"[^aAtTgGcCnN0-9\+\-]" => "")

                #changing characters to uppercase
                calls = replace(calls, "a" => "A")
                calls = replace(calls, "t" => "T")
                calls = replace(calls, "c" => "C")
                calls = replace(calls, "g" => "G")
                calls = replace(calls, "n" => "N")

                if occursin(r"[\+\-]", calls) == true
                    #finding insertions and deleations dynamically with regex and list comprehension
                    indels = unique([ join(vcat(m.captures[1], m.captures[2], m.captures[3][1:parse(Int, m.captures[2])]), "") for m in eachmatch(pattern, calls) ])

                    #checking to see if the indel passes the min threshold
                    for indel in indels
                        #counting the occurence 
                        indel_count = count(indel, calls)

                        #calculating a z-score for the coverage 
                        indel_z_score = ((indel_count - mean_coverage) / SD)

                        if min_threshold > alt_min_threshold
                            if indel_z_score >= min_threshold
                                #adding indel to the table
                                indels_to_process = vcat(indels_to_process, 
                                                         DataFrame([[x.Column1], [x.Column2], [x.Column3], [indel_count], [x.Column5], [x.Column6], [indel_z_score], [indel]], 
                                                                   ["ID", "Pos", "Ref", "Depth", "Bases", "Phred_quality", "coverage_z_scores", "Alt"]))

                                #removing the indel from the list of characters
                                calls = replace(calls, indel => "")

                            else
                                #removing the indel from the list of characters
                                calls = replace(calls, indel => "")

                            end

                        else
                            if indel_z_score >= alt_min_threshold
                                #adding indel to the table
                                indels_to_process = vcat(indels_to_process, 
                                                         DataFrame([[x.Column1], [x.Column2], [x.Column3], [indel_count], [x.Column5], [x.Column6], [indel_z_score], [indel]], 
                                                                   ["ID", "Pos", "Ref", "Depth", "Bases", "Phred_quality", "coverage_z_scores", "Alt"]))

                                #removing the indel from the list of characters
                                calls = replace(calls, indel => "")

                            else
                                #removing the indel from the list of characters
                                calls = replace(calls, indel => "")

                            end
                        end
                    end

                    #finding remaining unique characters
                    unique_calls = unique(split(calls, ""))

                else
                    #finding unique calls
                    unique_calls = unique(split(calls, ""))

                end

                #calling the position
                call_proportions = Dict(item => 0.0 for item in unique_calls)
                for call in unique_calls
                    call_proportions[call] += (count(call, calls) / x.Column4[1])

                end

                #using findmax function to return the top call
                top_nucleotide = findmax(call_proportions)

                if top_nucleotide[1] >= homo_min_freq
                    if top_nucleotide[2] != x.Column3[1]
                        #filtering for aDNA damage 
                        if x.Column3[1] == "C" && top_nucleotide[2] == "T"
                            #calculating the proportion of T vs t calls
                            T_proportions = count("T", x.Column5[1]) / count(r"[Tt]", x.Column5[1])

                            if T_proportions <= 0.3
                                x.Alt = top_nucleotide[2]

                            elseif T_proportions > 0.3 && T_proportions <= 0.8
                                if min_threshold > -1
                                    if x.coverage_z_scores >= min_threshold
                                        x.Alt = top_nucleotide[2]

                                    else
                                        x.Alt = "0"

                                    end

                                else
                                    if x.coverage_z_scores >= -1
                                        x.Alt = top_nucleotide[2]

                                    else
                                        x.Alt = "0"

                                    end
                                end

                            else
                                x.Alt = "0"

                            end

                        elseif x.Column3[1] == "G" && top_nucleotide[2] == "A"
                            #calculating the proportion of A vs a calls
                            a_proportions = count("a", x.Column5[1]) / count(r"[Aa]", x.Column5[1])

                            if a_proportions <= 0.3
                                x.Alt = top_nucleotide[2]

                            elseif a_proportions > 0.3 && a_proportions <= 0.8
                                if min_threshold > -1
                                    if x.coverage_z_scores >= min_threshold
                                        x.Alt = top_nucleotide[2]

                                    else
                                        x.Alt = "0"

                                    end

                                else
                                    if x.coverage_z_scores >= -1
                                        x.Alt = top_nucleotide[2]

                                    else
                                        x.Alt = "0"

                                    end
                                end

                            else
                                x.Alt = "0"

                            end

                        else
                            x.Alt = top_nucleotide[2]

                        end
                    
                    else
                        x.Alt = top_nucleotide[2]

                    end

                else
                    #filtering the calls for just those above the min threshold
                    hetero_calls = filter(n -> n.second >= hetero_min_freq, call_proportions)

                    #joining the calls and converting to a IUPAC code
                    joined_call = join(keys(hetero_calls))

                    if occursin("N", joined_call) == true
                        #handling the edge case of getting an N above the min threshold
                        non_N_keys = [ i for i in keys(hetero_calls) if occursin("N", i) == false ]

                        #pulling out the proportion of the N call
                        N_call_pro = hetero_calls["N"]

                        #setting up a new dict with updated proportions
                        non_N_hetero_calls = Dict("A" => (N_call_pro / 4),
                                                  "T" => (N_call_pro / 4),
                                                  "G" => (N_call_pro / 4),
                                                  "C" => (N_call_pro / 4))

                        #updating new dict with non N proportions from old dict
                        for old_call in non_N_keys
                            non_N_hetero_calls[old_call] += hetero_calls[old_call]

                        end

                        #filtering the calls for just those above the min threshold
                        hetero_calls = filter(n -> n.second >= hetero_min_freq, non_N_hetero_calls)

                        #joining the calls and converting to a IUPAC code
                        joined_call = join(keys(hetero_calls))

                        nuc_call = IUPAC_codes[joined_call]
                        if nuc_call != x.Column3[1]
                            x.Alt = nuc_call
                            
                        end

                    else

                        if length(joined_call) > 0
                            nuc_call = IUPAC_codes[joined_call]
                            if nuc_call != x.Column3[1]
                                x.Alt = nuc_call
                            
                            end

                        else
                            x.Alt = "N"
                    
                        end
                    end
                end
            end

        else
            #applying standard filters
            ### removing SNPs that dont have a min depth of 10
            filter!(:Column4 => n -> n >= 10, SNP_calls);
 
            ### calling SNPS and looking for potential aDNA damage 
            #generating a new col to store the calls
            SNP_calls.Alt = repeat(["0"], length(SNP_calls.Column4))

            #looping through eachrow of the table 
            for x in eachrow(SNP_calls)
                #creating a copy of the calls to manipulate
                calls = x.Column5 #copy here might be unneeded 

                #replacing any ref call with the ref nucleotide
                calls = replace(calls, r"[,.]" => "$(x.Column3)")

                #removing additional characters
                calls = replace(calls, r"[^aAtTgGcCnN0-9\+\-]" => "")

                #changing characters to uppercase
                calls = replace(calls, "a" => "A")
                calls = replace(calls, "t" => "T")
                calls = replace(calls, "c" => "C")
                calls = replace(calls, "g" => "G")
                calls = replace(calls, "n" => "N")

                if occursin(r"[\+\-]", calls) == true
                    #finding insertions and deleations dynamically with regex and list comprehension
                    indels = unique([ join(vcat(m.captures[1], m.captures[2], m.captures[3][1:parse(Int, m.captures[2])]), "") for m in eachmatch(pattern, calls) ])

                    #checking to see if the indel passes the min threshold
                    unique_calls = calls
                    for indel in indels
                        #counting the occurence 
                        indel_count = count(indel, unique_calls)

                        #calculating a z-score for the coverage 
                        indel_z_score = ((indel_count - mean_coverage) / SD)

                        if min_threshold > alt_min_threshold
                            if indel_z_score >= min_threshold
                                #adding indel to the table
                                indels_to_process = vcat(indels_to_process, 
                                                         DataFrame([[x.Column1], [x.Column2], [x.Column3], [indel_count], [x.Column5], [x.Column6], [indel_z_score], [indel]], 
                                                                   ["ID", "Pos", "Ref", "Depth", "Bases", "Phred_quality", "coverage_z_scores", "Alt"]))

                                #removing the indel from the list of characters
                                unique_calls = replace(unique_calls, indel => "")

                            else
                                #removing the indel from the list of characters
                                unique_calls = replace(unique_calls, indel => "")

                            end

                        else
                            if indel_z_score >= alt_min_threshold
                                #adding indel to the table
                                indels_to_process = vcat(indels_to_process, 
                                                         DataFrame([[x.Column1], [x.Column2], [x.Column3], [indel_count], [x.Column5], [x.Column6], [indel_z_score], [indel]], 
                                                                   ["ID", "Pos", "Ref", "Depth", "Bases", "Phred_quality", "coverage_z_scores", "Alt"]))

                                #removing the indel from the list of characters
                                unique_calls = replace(unique_calls, indel => "")

                            else
                                #removing the indel from the list of characters
                                unique_calls = replace(unique_calls, indel => "")

                            end
                        end
                    end

                    #finding remaining unique characters
                    unique_calls = unique(split(unique_calls, ""))

                else
                    #finding unique calls
                    unique_calls = unique(split(calls, ""))

                end

                #calling the position
                call_proportions = Dict(item => 0.0 for item in unique_calls)
                for call in unique_calls
                    call_proportions[call] += (count(call, calls)/x.Column4)

                end

                #using findmax function to return the top call
                top_nucleotide = findmax(call_proportions)

                if top_nucleotide[1] >= homo_min_freq
                    x.Alt = top_nucleotide[2]

                else
                    #filtering the calls for just those above the min threshold
                    hetero_calls = filter(n -> n.second >= hetero_min_freq, call_proportions)

                    #joining the calls and converting to a IUPAC code
                    joined_call = join(keys(hetero_calls))

                    if occursin("N", joined_call) == true
                        #handling the edge case of getting an N above the min threshold
                        non_N_keys = [ i for i in keys(hetero_calls) if occursin("N", i) == false ]

                        #pulling out the proportion of the N call
                        N_call_pro = hetero_calls["N"]

                        #setting up a new dict with updated proportions
                        non_N_hetero_calls = Dict("A" => (N_call_pro / 4),
                                                  "T" => (N_call_pro / 4),
                                                  "G" => (N_call_pro / 4),
                                                  "C" => (N_call_pro / 4))

                        #updating new dict with non N proportions from old dict
                        for old_call in non_N_keys
                            non_N_hetero_calls[old_call] += hetero_calls[old_call]

                        end

                        #filtering the calls for just those above the min threshold
                        hetero_calls = filter(n -> n.second >= hetero_min_freq, non_N_hetero_calls)

                        #joining the calls and converting to a IUPAC code
                        joined_call = join(keys(hetero_calls))

                        nuc_call = IUPAC_codes[joined_call]
                        if nuc_call != x.Column3
                            x.Alt = nuc_call
                            
                        end

                    else

                        if length(joined_call) > 0
                            nuc_call = IUPAC_codes[joined_call]
                            if nuc_call != x.Column3
                                x.Alt = nuc_call
                            
                            end

                        else
                            x.Alt = "N"
                    
                        end
                    end
                end
            end
        end

        #renaming the cols of the filtered table
        rename!(SNP_calls, Dict(:Column1 => :ID, 
                                :Column2 => :Pos,
                                :Column3 => :Ref,
                                :Column4 => :Depth,
                                :Column5 => :Bases,
                                :Column6 => :Phred_quality,
                                :coverage_z_scores => :coverage_z_scores,
                                :Alt => :Alt));

        #adding in the indel calls to the table 
        if length(indels_to_process.ID) > 0
            #loging the index of deleation events
            deleations = Vector{Int64}()

            for row in eachrow(indels_to_process)
                if occursin(r"[\-]", row.Alt)
                    #finding index of row
                    index  = [i for i in 1:nrow(SNP_calls) if SNP_calls.Pos[i] == row.Pos && SNP_calls.ID[i] == row.ID ]

                    #recalling the position
                    call_depth = row.Depth + convert(Int64, SNP_calls.Depth[index][1])

                    call_proportion = (row.Depth + count("*", SNP_calls.Bases[index][1])) / call_depth

                    if call_proportion >= homo_min_freq
                        #adding the index in the main table to the deleation list
                        append!(deleations, index);

                        #ammending calls in the table
                        row.Ref = SNP_calls.Ref[index][1]
                        row.Depth = SNP_calls.Depth[index][1]
                        row.Bases = SNP_calls.Bases[index][1]
                        row.Phred_quality = SNP_calls.Phred_quality[index][1]
                        row.coverage_z_scores = SNP_calls.coverage_z_scores[index][1]

                    elseif call_proportion < homo_min_freq && call_proportion >= hetero_min_freq
                        #adding the index in the main table to the deleation list
                        append!(deleations, index);

                        #ammending calls in the table
                        row.Ref = SNP_calls.Ref[index][1]
                        row.Depth = SNP_calls.Depth[index][1]
                        row.Bases = SNP_calls.Bases[index][1]
                        row.Phred_quality = SNP_calls.Phred_quality[index][1]
                        row.coverage_z_scores = SNP_calls.coverage_z_scores[index][1]
                        row.Alt = "N"

                    else
                        row.Alt = "0"

                    end
                end
            end

            #deleating any rows that we will replace with updated calls
            SNP_calls = SNP_calls[setdiff(1:nrow(SNP_calls), deleations), :];

            #adding the new rows to the table
            SNP_calls = vcat(SNP_calls, indels_to_process);

            #sorting the data so its in oder again 
            sort!(SNP_calls, [:ID, :Pos]);

        end

        #filtering for just the SNPs
        filter!(:Alt => n -> n != "0", SNP_calls);

        #masking possitons that have been provided by the user 
        #iporting sites
        if pos_to_mask != "NA"
            sites_to_mask = DataFrame(CSV.File(pos_to_mask, 
                                               delim = "\t",
                                               header = false))
            
            #Preallocate an empty vector for storing indices
            rows_to_remove = Vector{Int64}()  

            #The @inbounds macro is used to skip array bounds-checking inside 
            #the loop, which can speed up performance when you’re certain that
            #the indices are safe.
            @inbounds for i in eachindex(sites_to_mask.Column4)
                lower_limit = sites_to_mask.Column4[i]
                upper_limit = sites_to_mask.Column5[i]

                #due to the odered nature of the data we can utalise binary search
                #to massively increase the speed of checking if any of our SNPs fall 
                #into the regions to exclude.

                low_idx  = searchsortedfirst(SNP_calls.Pos, lower_limit) #finds the first index where the value is not less than lower_limit
                high_idx = searchsortedlast(SNP_calls.Pos, upper_limit) #finds the last index where the value is not greater than upper_limit

                if low_idx <= high_idx
                    append!(rows_to_remove, vcat(low_idx:high_idx))
                end
            end

            rows_to_remove = unique(sort(rows_to_remove))

            #removing the rows that match 
            SNP_calls = SNP_calls[setdiff(1:end, rows_to_remove), :]

        end


        #writing the filtered calls to file
        CSV.write("$(outpath)/$(table.Genome_ID).filtered_snps.tsv", 
                  header = true,
                  delim = "\t",
                  SNP_calls)

    catch exception
        println("\n \t * problem encountered while filtering pileup file: \n \t \t + Genome ID - $(table.Genome_ID) \n \n \t Exception: $exception")
        
    end
end


########################## defining the main function ##########################

function main()
    #importing varibles passed from the submission script as a dict 
    parsed_args = parse_commandline()

    #setting the base directory for the script
    baseDir::String = "$(parsed_args["output_dir"])/HR_pipeline_output"

    #checking if the output directory already exists or not
    if ispath(baseDir) == false
        mkpath(baseDir)

    end

    #importing the input table
    input_data = DataFrame(CSV.File(parsed_args["input_table"], 
                                    delim = "\t"))


    #### generating the pileup files 
    println("\n running mpileup... \n")

    #creating a the output filepath if needed 
    outpath::String = "$(baseDir)/pileup_files" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    @showprogress desc = "generating files..." Threads.@threads for x in eachrow(input_data)
        pileup(table = x, 
               min_base_quality = 20, #defualt 20, alt 25
               min_map_quality = 25, #defualt 25, alt 30
               outpath = outpath, 
               ref = parsed_args["reference_fasta"])
    end

    println("\n ...finished \n")

    
    #### filtering the pileup files 
    println("\n filtering pileup files... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/filtered_pileup_files" 

    if ispath(outpath) == false 
        mkpath(outpath)
    end

    @showprogress desc = "generating files..." Threads.@threads for x in eachrow(input_data)
        if isfile("$(outpath)/$(x.Genome_ID).filtered_snps.tsv") == false
            pileup_filtering(table = x, 
                             baseDir = baseDir,
                             SD_number = 2,
                             homo_min_freq  = 0.9,
                             hetero_min_freq = 0.1,
                             pos_to_mask = parsed_args["positions_to_mask"],
                             outpath = outpath)

        end
    end

    println("\n ...finished \n")

    println("\n --------------------------------------- pipeline complete --------------------------------------- \n")

end

main()

