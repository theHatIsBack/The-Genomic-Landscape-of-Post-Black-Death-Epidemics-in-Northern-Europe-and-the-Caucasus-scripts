################################################################################
#
# SNP filtering pipeline
# Pestis project 
# Cameron Ferguson, 15-08-2025
#
################################################################################

############################ setting up the session ############################

#setting the working enviroment 
#cd("/Users/cameronferguson/Documents/GitHub/y_pestis_project/SNP_filtering") #local enviroment for testing 
cd("/RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/SNP_filtering") #directory on workstation  

#activate dir
using Pkg
Pkg.activate(".")

#importing the libraries that we will need for the pipeline
using Base.Threads
using Statistics
using DataFrames
using StatsBase
using ArgParse
using FastaIO
using Random
using CSV

#setting a random seed for repoducability 
Random.seed!(42)


####### making a basic CLI to allow parsing info from submission script #######

function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table s begin
        "--Metadata_table", "-i"
            help = "Metadata file containing sample names, aDNA or modern, and the file path to the bams. Sample names must match those in the multivcfanalyzer table"
            arg_type = String
            #required = true
        "--output_dir", "-o"
            help = "filepath defining the output directory. defualt is '.' "
            arg_type = String
            #default = "./"
        "--multivcfanalyzer_SNP_table", "-S"
            help = "filepath defining the location of the multivcfanalyzer SNP table this table must be uncompressed"
            arg_type = String
            #default = "NA"
        "--SNP_alignment", "-s"
            help = "Whether the provided alingment file is a SNP alignment or a full alignment, Defualt is true"
            arg_type = Bool
            default = true
        "--MSA_file", "-m"
            help = "filepath defining the location of the MSA file, file must be uncompressed"
            arg_type = String
            #default = "NA"
        "--Tree_model", "-t"
            help = "Model to be used in the tree building, Defualt is GTR+F+ASC+R2"
            arg_type = String
            default = "GTR+F+ASC+R2"
        "--chromosome", "-c"
            help = "the name of the chromosome you want to use for the VCF file. defualt is NC_003143.1"
            arg_type = String
            default = "NC_003143.1" 
        "--genome_length", "-l"
            help = "the length of the genome that you want to use for the VCF file header. defualt is 4653727"
            arg_type = Int64
            default = 4653727

    end

    return parse_args(s)
end


########################## defining pipeline functions #########################

### SNP filtering functions 

#creating a funtion to find singletons in the dataset 
function singletons(snpTable::DataFrame; start_col::Int64 = 3, include_names::Bool = false)
    #converting the table to a Matrix
    snpMatrix = Matrix(snpTable)

    #transposing the Matrix
    snpMatrix = permutedims(snpMatrix)

    #creating a matrix for the results 
    snp_allele_num = Vector{Int32}()
    genome_names = names(snpTable)[start_col:ncol(snpTable)]
    genomes = Vector{String}()

    if include_names == true
        #looping through all of the columns
        for x in 1:size(snpMatrix)[2]
            #pull out each column of the Matrix and find the unique values
            characters = unique(snpMatrix[start_col:size(snpMatrix)[1], x])

            #Using list comprehension and regex to find the indices of all "N" and "." in the list 
            indices = [ i for (i, item) in enumerate(characters) if occursin(r"[.N]", item) ]

            #removing those matches from the characters list 
            deleteat!(characters, indices)

            if length(characters) == 1
                col = snpMatrix[start_col:size(snpMatrix)[1], x]

                #use list comprehension to find the indices of all matches
                indices = [ i for (i, item) in enumerate(col) if occursin(characters[1], item) ]

                if length(indices) == 1 
                    snpNum = 1
                    genome = genome_names[indices[1]]

                else
                    snpNum = 0
                    genome = "0"
                end

            else
                snpNum = 0
                genome = "0"
            end

            push!(snp_allele_num, snpNum)
            push!(genomes, genome)

        end

        return hcat(snp_allele_num, genomes)
        
    else
        #looping through all of the columns
        for x in 1:size(snpMatrix)[2]
            #pull out each column of the Matrix and find the unique values
            characters = unique(snpMatrix[start_col:size(snpMatrix)[1], x])

            #Using list comprehension and regex to find the indices of all "N" and "." in the list 
            indices = [ i for (i, item) in enumerate(characters) if occursin(r"[.N]", item) ]

            #removing those matches from the characters list 
            deleteat!(characters, indices)

            if length(characters) == 1
                col = snpMatrix[start_col:size(snpMatrix)[1], x]

                #use list comprehension to find the indices of all matches
                indices = [ i for (i, item) in enumerate(col) if occursin(characters[1], item) ]

                if length(indices) == 1 
                    snpNum = 1

                else
                    snpNum = 0
                end

            else
                snpNum = 0
            end

            push!(snp_allele_num, snpNum)
            
        end

        return snp_allele_num

    end
end


#writting a function to filter out singletons less then 50bp apart 
function remove_singletons_less_than_50bp_appart!(tempTable::DataFrame; start_pos::Int64 = 3)
    #finding the sigletons
    singleton_list = singletons(tempTable, start_col = start_pos)

    #creating a table of singletons and positions 
    posintions_and_singletons = DataFrame(Position = tempTable.Position, singletons = singleton_list)
    
    #filtering the table for just singletons
    filter!(:singletons => n -> n == 1, posintions_and_singletons)

    #checking that the singletons are more then 50bp appart and if there not removing them
    for x in 1:nrow(posintions_and_singletons)
        if (x + 1) < nrow(posintions_and_singletons)
            if (posintions_and_singletons.Position[x + 1] - posintions_and_singletons.Position[x]) < 50
                filter!(:Position => n -> n != posintions_and_singletons.Position[x], tempTable) 
                filter!(:Position => n -> n != posintions_and_singletons.Position[x + 1], tempTable) 
                
            end
        end
    end

    return tempTable

end


#function to remove singletons with gaps in genomic coverage within the evaluated window around the mutaion(100bp)
function assesing_singleton_coverage_within_a_100bp_window(;SNP_data::DataFrame, coverage_info::DataFrame, start_pos::Int64 = 5)
    #the first step is to create a table of the remaining SNPs after the filtering steps
    #finding which of the SNPs are sigletons
    singleton_list = singletons(SNP_data, 
                                start_col = start_pos, 
                                include_names = true)

    #creating a table of singletons and positions 
    posintions_and_singletons = DataFrame(Position = SNP_data[:, 1], 
                                          singletons = singleton_list[:, 1], 
                                          genomes = singleton_list[:, 2])
     
    #filtering the table for just the remaining singletons
    filter!(:singletons => n -> n == 1, posintions_and_singletons)

    #creating an output list for positions that need to be removed
    failed_test_positions = Vector{Int64}()
     
    #cycle through the remaining singletons and look at the coverage inside of a 50bp window 
    for x in 1:nrow(posintions_and_singletons)
        genome = posintions_and_singletons.genomes[x]
        simp_genome_name = split(genome, ".unifiedgenotyper")[1]
        pos = posintions_and_singletons.Position[x]

        #change to 50 either side of the snp
        if (pos - 50) < 0
            start_Point = 1
            end_Point = pos + 50

        else
            start_Point = pos - 50
            end_Point = pos + 50

        end
        
        #finding the index for the col name with list comprehension
        indices = [ index for (index, item) in enumerate(names(coverage_info)) if occursin(Regex(simp_genome_name), item) ]

        #pulling out the 50bp window around each side of the SNP
        coverage_window = coverage_info[start_Point:end_Point, indices[1]]

        for y in coverage_window
            if y == 0
                push!(failed_test_positions, pos)
                break

            end
        end
    end

    return failed_test_positions

end


#creating a function to identify any singletons that are in known hypermutators
function remove_singletons_in_known_hypermutators(;SNP_data::DataFrame, start_pos::Int64 = 3)
    #using binary search to find all of the SNPs that are in the hypermutator regions
    #Preallocate an empty vector for storing indices
    rows_to_remove = Vector{Int64}()  

    #bounds of the hypermutator genes recA and mutS
    hypermutator_pos = [3687182 3688252; 3741342 3743897]

    #looping through each of the genes
    for i in 1:size(hypermutator_pos)[1]
        lower_limit = hypermutator_pos[i, 1]
        upper_limit = hypermutator_pos[i, 2]

        #due to the odered nature of the data we can utalise binary search
        #to massively increase the speed of checking if any of our SNPs fall 
        #into the regions to exclude.

        low_idx  = searchsortedfirst(SNP_data[:, 1], lower_limit) #finds the first index where the value is not less than lower_limit
        high_idx = searchsortedlast(SNP_data[:, 1], upper_limit) #finds the last index where the value is not greater than upper_limit

        if low_idx <= high_idx
            append!(rows_to_remove, low_idx:high_idx)

        end
    end 

    #checking if there are any SNPs in those genes 
    if length(rows_to_remove) == 0
        return 0

    else

        #if there are any SNPs in the recA and mutS genes then we need to check if
        #they are singletons and if they are remove them 

        #creating a table of singletons and positions 
        singletons_df = DataFrame(hcat(singletons(SNP_data, 
                                                  start_col = start_pos), SNP_data), 
                                  vcat("singletons", names(SNP_data)))
    
        #indexing the table for just the SNPs in the hypermutator genes
        singletons_df = singletons_df[rows_to_remove, :]

        #filtering the table for just singletons
        filter!(:singletons => n -> n == 1, singletons_df)

        if nrow(singletons_df) == 0 
            return 0 

        else
            return singletons_df[:, 2]
        
        end
    end
end


#creating a function to identify any singletons that are more then 2 SD away from the mean coverage of the genome
function assesing_SNP_coverage(;SNP_data::DataFrame, coverage_info::DataFrame, number_of_standard_deviations::Float64 = 3.0, start_pos::Int64 = 3)
    #the first step is to create a table of the remaining SNPs after the filtering steps
    #finding which of the SNPs are sigletons

    #creating a table of singletons and positions 
    singletons_df = DataFrame(hcat(singletons(SNP_data, 
                                              start_col = start_pos), SNP_data), 
                              vcat("singletons", names(SNP_data)))
    
    #filtering the table for just singletons
    filter!(:singletons => n -> n == 1, singletons_df)

    #removing singltons col from the table
    singletons_df = singletons_df[:, 2:end]

    #creating an output list for positions that need to be removed
    failed_test_positions = Vector{Int64}()
     
    for col_num in start_pos:ncol(singletons_df)
        genome = singletons_df[:, [1,col_num]]

        #using list comprehension and regex to find the indices of all "N" and "." in the list 
        index_of_Ns = [ i for (i, item) in enumerate(genome[:, 2]) if occursin(r"[.N]", item) ]

        #removing any Occurrences of N or .
        posintions_and_SNPs = genome[Not(index_of_Ns), :]

        #removing file exstensions from the genome names 
        simp_genome_name = split(names(posintions_and_SNPs)[2], ".unifiedgenotyper")[1]

        #pulling out the position of the SNPs 
        pos = posintions_and_SNPs[:, 1]

        #finding the index for the col name that matches our genome name with list comprehension
        indices = [ index for (index, item) in enumerate(names(coverage_info)) if occursin(Regex(simp_genome_name), item) ]

        #pulling out the coverage for the SNPs 
        coverage_SNPS = coverage_info[pos, indices[1]]

        #calculating the mean coverage of the alignment
        mean_coverage = mean(coverage_SNPS)

        #calculating 1 standard deviation 
        SD = std(coverage_SNPS)

        #calculating the z scores 
        SNPs_coverage_z_scores = zscore(coverage_SNPS, mean_coverage, SD)

        #cycle through the remaining SNPs and look at the coverage of the SNPs
        for x in 1:nrow(posintions_and_SNPs)
            if SNPs_coverage_z_scores[x] > number_of_standard_deviations
                push!(failed_test_positions, pos[x])

            elseif SNPs_coverage_z_scores[x] < (-number_of_standard_deviations)
                push!(failed_test_positions, pos[x])

            end
        end
    end

    #removing duplicates from the list of positions
    return unique(failed_test_positions)

end


#creating a function to filter out and remove snps with a proportion of N's over an ammount specifeid by the user 
function assesing_proportion_of_N_per_SNP(;SNP_data::DataFrame, proportion_of_N_calls_accepted::Float64 = 0.2, start_pos::Int64 = 2)

    #creating a matrix without the position information
    snpMatrix = Matrix(SNP_data[:, start_pos:ncol(SNP_data)])

    #transposing the Matrix
    snpMatrix = permutedims(snpMatrix)

    #creating a matrix for the results 
    snp_that_fail = Vector{Int32}()

    #looping through all of the columns
    for x in 1:size(snpMatrix)[2]

        #pulling out the calls per genome for each snp
        snp = snpMatrix[:, x]

        #finding the total number of calls 
        num_of_calls = length(snp)

        #Using list comprehension and regex to find the indices of all "N" in the list 
        number_of_Ns = length([ i for (i, item) in enumerate(snp) if occursin(r"[N]", item) ])

        proportion_of_N_calls = number_of_Ns / num_of_calls

        if proportion_of_N_calls > proportion_of_N_calls_accepted
            push!(snp_that_fail, SNP_data[:, 1][x])

        end
    end

    return snp_that_fail

end


#creating a function to filter out and remove snps with a proportion of N's over an ammount specifeid by the sure 
function assesing_proportion_of_N_per_genome(;SNP_data::DataFrame, start_pos::Int64 = 2)

    #creating a matrix without the position information
    snp_info = SNP_data[:, start_pos:ncol(SNP_data)]

    #creating a matrix for the results 
    genome_name = Vector{String}()
    proportion_of_n = Vector{Float64}()

    #looping through all of the columns
    for x in 1:ncol(snp_info)

        #pulling out the name of the genome
        genome = split(names(snp_info)[x], ".unifiedgenotyper")[1]
        push!(genome_name, genome)

        #pulling out the calls per genome for each snp
        snp = snp_info[:, x]

        #finding the total number of calls 
        num_of_calls = length(snp)

        #Using list comprehension and regex to find the indices of all "N" in the list 
        number_of_Ns = length([ i for (i, item) in enumerate(snp) if occursin(r"[N]", item) ])

        proportion_of_N_calls = number_of_Ns / num_of_calls

        
        push!(proportion_of_n, proportion_of_N_calls)

    end

    return hcat(genome_name, proportion_of_n)

end


#creating a function to find the positions of all the singletons in a genome
function singletons_in_genome(;SNP_data::DataFrame, genome::String, start_pos::Int64 = 2)
    #the first step is to create a table of the remaining SNPs after the filtering steps
    #finding which of the SNPs are sigletons
    singleton_list = singletons(SNP_data, 
                                start_col = start_pos, 
                                include_names = true)

 
    #creating a table of singletons and positions
    posintions_and_singletons = DataFrame(Position = SNP_data[:, 1], 
                                          singletons = singleton_list[:, 1], 
                                          genomes = singleton_list[:, 2])
      
    #filtering the table for just the remaining singletons 
    filter!(:singletons => n -> n == 1, posintions_and_singletons)

    #finding all singletons specific to the user specifeid genome
    pos = [ i for (i, element) in enumerate(posintions_and_singletons.genomes) if occursin(Regex(genome), element) ]

    singletons_positions = posintions_and_singletons[pos, 1]
    
    return singletons_positions

end


#first look for only singltons as if a SNP only apears once then it stands to reason that its more likely to be due to damage and 
#then use the coverage information. So if a sample has a classic base change that would be attributed to damage (G->A, C->T) we could 
#requrie a higher threshold to make the call rather than 3x we could do say 5x focusing on just the samples that are ancient

#function to find sites that are likely to be due to aDNA damage
function deamination_site(;SNP_data::DataFrame, coverage_info::DataFrame, min_SNP_fold_coverage::Int64 = 5, start_pos::Int64 = 2)
    #the first step is to create a table of the remaining SNPs after the filtering steps
    #finding which of the SNPs are sigletons
    singleton_list = singletons(SNP_data, 
                                start_col = start_pos, 
                                include_names = true)

    #creating a list of all of the G -> A and c -> T transitions
    #converting the table to a Matrix
    snpMatrix = Matrix(SNP_data)

    #transposing the Matrix
    snpMatrix = permutedims(snpMatrix)

    #creating a matrix for the results 
    snp_allele_num = Vector{Int32}()

    #looping through all of the columns
    for x in 1:size(snpMatrix)[2]
        #pull out each column of the Matrix and find the unique values
        characters = unique(snpMatrix[start_pos:size(snpMatrix)[1], x])

        #Using list comprehension and regex to find the indices of all "N" and "." in the list 
        indices = [ i for (i, item) in enumerate(characters) if occursin(r"[.N]", item) ]

        #removing those matches from the characters list 
        deleteat!(characters, indices)

        snpNum = 0

        for char in characters
            if SNP_data.Ref[x] == "G" && char == "A"
                snpNum = 1

            elseif SNP_data.Ref[x] == "C" && char == "T" 
                snpNum = 1

            end
        end

        push!(snp_allele_num, snpNum)

    end


    #creating a table of singletons, positions, and G -> A/C -> T transitions
    posintions_and_singletons = DataFrame(Position = SNP_data[:, 1], 
                                          singletons = singleton_list[:, 1], 
                                          transitions = snp_allele_num,
                                          genomes = singleton_list[:, 2])
     
    #filtering the table for just the remaining singletons that might be damage
    filter!(:singletons => n -> n == 1, posintions_and_singletons)
    filter!(:transitions => n -> n == 1, posintions_and_singletons)

    #finding the names of the genomes 
    genome_names = unique(posintions_and_singletons[:, 4])

    #creating an output list for positions that need to be removed
    failed_test_positions = Vector{Int64}()

    #cycle through the remaining singletons and look at the coverage of the singletons 
    for col_num in 1:length(genome_names)
        #removing file exstensions from the genome names 
        simp_genome_name = split(genome_names[col_num], ".unifiedgenotyper")[1]

        #finding the col position of the genome
        genome_pos = [ index for (index, item) in enumerate(names(SNP_data)) if occursin(Regex(simp_genome_name), item) ]

        #pulling out the genome from the snp data
        genome = SNP_data[:, [1,genome_pos[1]]]

        #Using list comprehension and regex to find the indices of all "N" and "." in the list 
        index_of_Ns = [ i for (i, item) in enumerate(genome[:, 2]) if occursin(r"[.N]", item) ]

        #removing any Occurrences of N or .
        posintions_and_SNPs = genome[Not(index_of_Ns), :]

        #pulling out the position of the SNPs 
        pos = posintions_and_SNPs[:, 1]

        #finding the index for the col name in the coverage table that matches our genome name with list comprehension
        indices = [ index for (index, item) in enumerate(names(coverage_info)) if occursin(Regex(simp_genome_name), item) ]

        #pulling out the coverage for the SNPs 
        coverage_SNPS = coverage_info[pos, indices[1]]

        #calculating the mean coverage of the SNPs
        mean_coverage = mean(coverage_SNPS)

        #calculating 1 standard deviation 
        SD = std(coverage_SNPS)

        #pulling out the positions of the potential damage snps identified
        filtered_positions_and_singletons = filter(:genomes => n -> n == genome_names[col_num], posintions_and_singletons)
        potential_damage_pos = filtered_positions_and_singletons[:, 1]

        #pulling out coverage of the potential damage snps identified
        potential_damage_coverage = coverage_info[potential_damage_pos, indices[1]]

        #calculating the z scores 
        SNPs_coverage_z_scores = [((x - mean_coverage) / SD) for x in potential_damage_coverage]

        #calculating the z-score for the min threshold given this genomes distrobution 
        min_threshold = (min_SNP_fold_coverage - mean_coverage) / SD
        
        #cycle through the remaining SNPs and look at the coverage of the SNPs
        if min_threshold > -1
            for x in 1:nrow(filtered_positions_and_singletons)
                if SNPs_coverage_z_scores[x] < min_threshold
                    push!(failed_test_positions, potential_damage_pos[x])
    
                end
            end

        else
            for x in 1:nrow(filtered_positions_and_singletons)
                if SNPs_coverage_z_scores[x] < -1
                    push!(failed_test_positions, potential_damage_pos[x])
    
                end
            end
        end
    end

    return failed_test_positions

end


#creating a function that will calculate how many alleles are at each snp Position
function multiallelic(snpTable::DataFrame; start_col::Int64 = 3)
    #converting the table to a Matrix
    snpMatrix = Matrix(snpTable)

    #transposing the Matrix
    snpMatrix = permutedims(snpMatrix)

    #creating a matrix for the results 
    snp_allele_num = Vector{Int32}()

    #looping through all of the columns
    for x in 1:size(snpMatrix)[2]
        #pull out each column of the Matrix and find the unique values
        characters = unique(snpMatrix[start_col:size(snpMatrix)[1], x])

        #Using list comprehension and regex to find the indices of all "N" and "." in the list 
        indices = [ i for (i, item) in enumerate(characters) if occursin(r"[.N]", item) ]

        #removing those matches from the characters list 
        deleteat!(characters, indices)

        #getting the number of snp's
        snpNum = length(characters)

        push!(snp_allele_num, snpNum)

    end
    
    return snp_allele_num

end


#function for creating cov table
function cov_table(;bam_file_data::DataFrame, SNP_table::DataFrame, outpath::String, genome_len::Int64 = 4653727)
    #creating the temp and error directories 
    if ispath("$(outpath)/temp") == false
        mkpath("$(outpath)/temp")

    end

    if ispath("$(outpath)/error_messages") == false
        mkpath("$(outpath)/error_messages")

    end


    #generating all of the depth files needed
    Threads.@threads for file in eachrow(bam_file_data)
        #defining the command to run the depth command 
        command = pipeline(`samtools depth -a $(file.filepath)`, 
                            stdout = "$(outpath)/temp/$(file.sample_name).depth.txt",
                            stderr = "$(outpath)/error_messages/$(file.sample_name).depth.errs.txt")

        #if the file hasn't been generated attempt and use a try-catch block to catch any errors 
        if isfile("$outpath/temp/$(file.sample_name).depth.txt") == false    
            try
                run(command)

            catch exception
                println("\n \t * problem encountered while generating depth file: \n \t \t + Genome ID - $(file.sample_name) \n \n \t Exception: $exception")
        
            end
        end
    end

    #processing depth files into table

    #create a dict of file names and file tracks 
    files = Dict()
    for file in eachrow(bam_file_data)
        files[file.sample_name] = "$outpath/temp/$(file.sample_name).depth.txt"

    end

    #pulling out column names 
    colnames = [ split(i, ".unifiedgenotyper")[1] for i in names(SNP_table)[3:end] ]

    #creating a output dataframe 
    coverage_matrix = zeros(Int64, genome_len, length(files))

    try 
        for (i1, name) in enumerate(colnames)
            table_df = DataFrame(CSV.File(files[name], delim = "\t"))
            coverage = table_df[:, 3]

            for (i2, depth) in enumerate(coverage)
                if depth == 0 
                    continue

                else
                    coverage_matrix[i2, i1] = depth

                end
            end
        end

        #adding "Position" as the first colname
        colnames = vcat("Position", colnames)

        #adding positions and col names to the matrix
        coverage_matrix = DataFrame(hcat(vcat(1:genome_len), coverage_matrix), colnames)
        
    catch exception
        println("\n \t * problem encountered while generating depth table: \n \n \t Exception: $exception")

    end

    #exporting the table 
    CSV.write("$(outpath)/coverage_table.tsv", 
              delim = "\t", 
              coverage_matrix)

    #clean up temp files
    rm("$(outpath)/temp", recursive = true)

    return "$(outpath)/coverage_table.tsv"

end


#creating a function to return just aDNA sampels
function aDNA_genomes(SNP_table::DataFrame, metadata_table::DataFrame)
    #pulling out the aDNA sample names
    aDNA_samples = filter(:aDNA_sample => n -> n == 1, metadata_table)

    index = Vector{Int64}()

    for (i, col_name) in enumerate(names(SNP_table))
        for samp_name in aDNA_samples.sample_name
            if occursin(samp_name, col_name) == true
                push!(index, i)
                break

            end
        end
    end

    return index

end


#function for the SNP filtering workflow
function SNP_filtering_workflow(;SNP_data::DataFrame, coverage_data::String, metadata::DataFrame)
    #creating a new DataFrame
    filtered_snpTable_df = copy(SNP_data)

    ### 1) Removing the multiallelic sites from the SNP table
    snp_allele_num = multiallelic(filtered_snpTable_df, start_col = 3)

    #getting the index of the multiallelic sites
    multiallelic_sites = [ i for (i, num) in enumerate(snp_allele_num) if num < 2 ]

    #removing multiallelic sites from the table 
    filtered_snpTable_df = filtered_snpTable_df[multiallelic_sites, :]


    ### 2) Remove if there is another SNP within a 50bp window

    #filtering out singletons less then 50bp apart 
    remove_singletons_less_than_50bp_appart!(filtered_snpTable_df, start_pos = 3)


    ### 3) Keep if there are no gaps in genomic coverage within the evaluated window (100bp)

    #importing coverage data
    coverage_data_df = DataFrame(CSV.File(coverage_data, delim = "\t"))

    sites_that_failed_the_filter = assesing_singleton_coverage_within_a_100bp_window(SNP_data = filtered_snpTable_df,
                                                                                     coverage_info = coverage_data_df,
                                                                                     start_pos = 3)

    #removing the SNPs that failed the filter 
    for x in sites_that_failed_the_filter
        filter!(:Position => n -> n != x, filtered_snpTable_df)

    end


    ### 4) identifying SNPs with a coverage > or < 2/3 SD from the mean

    sites_with_abnormal_coverage = assesing_SNP_coverage(SNP_data = filtered_snpTable_df,
                                                         coverage_info = coverage_data_df,
                                                         number_of_standard_deviations = 3.0, 
                                                         start_pos = 3)

    #removing the SNPs that failed the filter 
    for x in sites_with_abnormal_coverage
        filter!(:Position => n -> n != x, filtered_snpTable_df)

    end


    ### 5) identifying and removing SNPs with a high proportion of "N" calls 

    sites_with_high_proportion_of_N = assesing_proportion_of_N_per_SNP(SNP_data = hcat(filtered_snpTable_df[:, [1,2]], filtered_snpTable_df[:, aDNA_genomes(filtered_snpTable_df, metadata)]),
                                                                       proportion_of_N_calls_accepted = 0.25, 
                                                                       start_pos = 3)

    #removing the SNPs that failed the filter 
    for x in sites_with_high_proportion_of_N 
        filter!(:Position => n -> n != x, filtered_snpTable_df) 

    end


    ### 6) identifying genomes with a high proportion of "N" calls 

    sites_with_high_proportion_of_N_per_genome = assesing_proportion_of_N_per_genome(SNP_data = filtered_snpTable_df, 
                                                                                     start_pos = 3)

    #finding the genomes over a threshold
    genome_names = sites_with_high_proportion_of_N_per_genome[[ i for (i, element) in enumerate(sites_with_high_proportion_of_N_per_genome[:, 2]) if element > 0.4 ], :][:,1] 

    if length(genome_names) >= 1
        positions_to_drop = Vector{Int64}()
        for x in genome_names
            pos = singletons_in_genome(SNP_data = filtered_snpTable_df, 
                                       genome = x,
                                       start_pos = 3)

            for y in pos
                push!(positions_to_drop, y) 

            end
        end

        #removing the SNPs that failed the filter 
        for x in positions_to_drop
            filter!(:Position => n -> n != x, filtered_snpTable_df) 

        end
    end


    ### 7) identifying SNPs that could be damage 

    sites_with_potential_damage = deamination_site(SNP_data = hcat(filtered_snpTable_df[:, [1,2]], filtered_snpTable_df[:, aDNA_genomes(filtered_snpTable_df, metadata)]),
                                                   coverage_info = coverage_data_df,
                                                   min_SNP_fold_coverage = 5,
                                                   start_pos = 3)

    #removing the SNPs that failed the filter 
    for x in sites_with_potential_damage
        filter!(:Position => n -> n != x, filtered_snpTable_df) 

    end


    ### 8) identifying any singletons that are in known hypermutators
    hypermutator_sites = remove_singletons_in_known_hypermutators(SNP_data = filtered_snpTable_df, 
                                                                  start_pos = 3)

    if hypermutator_sites != 0
        #removing the SNPs that failed the filter 
        for x in hypermutator_sites
            filter!(:Position => n -> n != x, filtered_snpTable_df) 

        end
    end

    return filtered_snpTable_df, genome_names

end

#function to extract the sites that need to be masked 
#defualt behavour of this function is to take the snp alignment, to pass full alignment you need to change the flag to true 
function sites_to_be_masked(;filtered_SNP_table::DataFrame, SNP_table::DataFrame, full_alignment::Bool = false)
    if full_alignment == true
        bases_to_be_masked = SNP_table

    else
        bases_to_be_masked = DataFrame(hcat(1:nrow(SNP_table), SNP_table), 
                                       vcat("SNP_alignmet_positions", names(SNP_table)))

    end
    
    indecies = Vector{Int64}()

    for x in 1:nrow(filtered_SNP_table)
        index = [ i for (i, item) in enumerate(bases_to_be_masked.Position) if filtered_SNP_table.Position[x] == item ]
        push!(indecies, index[1])
        
    end

    bases_to_be_masked = bases_to_be_masked[Not(indecies), :]

    return bases_to_be_masked

end
 

#function to mask the alignment
#creating a function to mask the alignment
function mask_alignment(;masking_table::DataFrame, alignment::String, outpath::String, full_alignment::Bool = false)
    if full_alignment == true
        for (name, seq) in FastaReader(alignment)
            #using list comprehension with pattern matching to find a match in the list of strings
            index = [ index for (index, seq_name) in enumerate(names(masking_table)) if occursin(name, seq_name) ]
        
            #using the index to pull out the col we need
            col = masking_table[:, index[1]]
        
            #finding all the Occurrences of "N" or "." 
            pos_to_remove = [ index for (index, nucleotide) in enumerate(col) if occursin(r"[.N]", nucleotide) ]
            positions_to_mask = masking_table[Not(pos_to_remove), 1]
        
            #convert the string to a vector
            nuc_list = collect(seq)
        
            #mask the positions 
            for x in positions_to_mask
                nuc_list[x] = 'N'
            end
        
            #convert back to a string 
            seq = join(nuc_list)
    
            #appending the masked sequnce to file
            FastaWriter("$(outpath)/masked_snpAlignment.fasta", "a") do fw
                for (desc, sequence) in [(name, seq)]
                    writeentry(fw, desc, sequence)

                end
            end
        end
        
    else
        for (name, seq) in FastaReader(alignment)
            #pulling out the positions in the alignment that didn't meet our filters
            positions_to_mask = masking_table[:, 1]
            
            #this works by pulling out each line of the fasta file and delating the positions of the singletons 
            #and appending the output to a new file

            #convert the string to a vector
            nucleotide_list = collect(seq)
        
            #mask the positions 
            deleteat!(nucleotide_list, positions_to_mask)
        
            #convert back to a string 
            seq = join(nucleotide_list)
    
            #appending the masked sequnce to file
            FastaWriter("$(outpath)/masked_snpAlignment.fasta", "a") do fw
                for (desc, sequence) in [(name, seq)]
                    writeentry(fw, desc, sequence)

                end
            end
        end
    end
end


#function to remove genomes from the msa 
function dropping_genomes_from_alignment(;alignment::String, genomes::Vector{String}, outpath::String)
    file_name = "$(outpath)/masked_snpAlignment_with_dropped_genomes.fasta"

    for x in 1:length(genomes)
	    if x == 1
		    FastaWriter(file_name, "w") do fw
			    for (name, seq) in FastaReader(alignment)
				    if occursin(Regex(genomes[x]), name) != true 
					    #writing the masked sequnces to file
					    for (desc, sequence) in [(name, seq)]
						    writeentry(fw, desc, sequence)

					    end
				    end
			    end
		    end

	    else
		    alignment = file_name

		    FastaWriter(file_name, "w") do fw
			    for (name, seq) in FastaReader(alignment)
				    if occursin(Regex(genomes[x]), name) != true 
					    #writing the masked sequnces to file
					    for (desc, sequence) in [(name, seq)]
						    writeentry(fw, desc, sequence)

					    end
				    end
			    end
		    end
	    end
    end
end


#tree building function 
function tree_building(;alignment::String, model::String, outpath::String, name::String)
    #defining the command to run the Iqtree 
    command = pipeline(`iqtree2 -s $(alignment) \
                                --prefix $(outpath)/$(name) \
                                -T AUTO \
                                -m $(model) \
                                --seqtype DNA \
                                -B 1000 \
                                -alrt 1000 \
                                -czb`, 
                        stdout = "$(outpath)/$(name).Iqtree_run.txt",
                        stderr = "$(outpath)/error_messages/$(name).Iqtree_run.errs.txt")

    #creating the error directory 
    if ispath("$(outpath)/error_messages") == false
        mkpath("$(outpath)/error_messages")

    end

    #attempt and use a try-catch block to catch any errors 
    try
        run(command)

    catch exception
        println("\n \t * problem encountered while generating tree file: \n \t \t + Name - $(name) \n \n \t Exception: $exception")
        
    end
    
    return "$(outpath)/$(name).contree"

end


#function to find homoplasic sites
function finding_homoplaysies(;alignment::String, tree_file::String, snpTable::DataFrame, outpath::String)
    #finding the full path to the HomoplasyFinder script
    HomoplasyFinder = realpath("HomoplasyFinder.jar")

    #defining the command to run the Iqtree 
    command = pipeline(`java -jar $(HomoplasyFinder) \
                             --fasta $(alignment) \
                             --tree $(tree_file)`, 
                        stdout = "$(outpath)/homoplasyFinder_run.txt",
                        stderr = "$(outpath)/error_messages/HomoplasyFinder_run.errs.txt")

    #creating the error directory 
    if ispath("$(outpath)/error_messages") == false
        mkpath("$(outpath)/error_messages")

    end

    #attempt and use a try-catch block to catch any errors 
    try
        cd(outpath)
        run(command)

    catch exception
        println("\n \t * problem encountered while generating homoplasy files: \n \n \t Exception: $exception")
        
    end

    #finding the name of the report file
    file = [ i for i in readdir(outpath) if occursin("consistencyIndexReport", i) ]

    #importing the homoplasy dataset
    homoplasy_data = DataFrame(CSV.File("$(outpath)/$(file[1])",
                                        delim = "\t"))

    #removing sites that are homoplasic
    homoplasic_sites = filter(:ConsistencyIndex => n -> n < 0.5, homoplasy_data)
        
        
    #looking at this it looks like the Positions given by homoplasyFinder are from the snp alignment
    flt_snpTable_df = snpTable[Not(homoplasic_sites.Position), :]   
    
    return flt_snpTable_df

end


#creating a function to export the filtered snp table as a vcf file 
#in theory the file format sounds quite simple first we need to create a header with some metadata about the file 
#then after that we create a tab delim table that must contain the following cols 
#    #CHROM   ->     suplied by the user
#    POS      ->     can get it from the filtered snp table 
#    ID       ->     fill col with "."
#    REF      ->     can get this from the filtered snp table 
#    ALT      ->     can get this from the filtered snp table 
#    QUAL     ->     fill col with "."
#    FILTER   ->     fill col with "."
#    INFO     ->     fill col with "."
function snpTable_to_VCF(;input_table::DataFrame, start_pos::Int64, chromosome::String, genome_size::Int64, output_file::String, quotes_around_genome_names::Bool = false)
    #finding the snp calls
    snpMatrix = Matrix(input_table[:, start_pos:ncol(input_table)])

    #transposing the Matrix
    snpMatrix = permutedims(snpMatrix)

    #creating a matrix for the results 
    snp_alleles = Vector{String}()

    #looping through all of the columns
    for x in 1:size(snpMatrix)[2]
        #pull out each column of the Matrix and find the unique values
        characters = unique(snpMatrix[:, x])

        #Using list comprehension and regex to find the indices of all "." in the list 
        indices = [ i for (i, item) in enumerate(characters) if occursin(r"[.]", item) ]

        #removing those matches from the characters list 
        deleteat!(characters, indices)

        #finding all Occurrences of "N"
        indices = [ i for (i, item) in enumerate(characters) if occursin(r"[N]", item) ]

        if length(indices) > 0
            deleteat!(characters, indices)

            if length(characters) > 1
                push!(snp_alleles, join(characters, ","))
            
            else        
                push!(snp_alleles, join(characters))
            
            end

        else
            if length(characters) > 1
                push!(snp_alleles, join(characters, ","))
            
            else        
                push!(snp_alleles, join(characters))
            
            end
        end
    end

    #creating a table for the manditory cols 
    manditory_cols = DataFrame(hcat(repeat([chromosome], nrow(input_table)),
                                    input_table.Position,
                                    repeat(["."], nrow(input_table)),
                                    input_table.Ref,
                                    snp_alleles,
                                    repeat(["."], nrow(input_table)),
                                    repeat(["."], nrow(input_table)),
                                    repeat(["."], nrow(input_table)),
                                    repeat(["GT"], nrow(input_table))),
                               ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"])


    #converting snp table to be numeric 
    #loop through and find all instances of the alt and replace with a number 
    for x in 1:size(snpMatrix)[2]
        calls = manditory_cols.ALT[x]

        #find all mathches for "." (same as ref)
        indexes = [ i for (i, element) in enumerate(snpMatrix[:, x]) if occursin(".", element) ]

        #looping through and altering all of the indexes 
        for pos in indexes
            snpMatrix[pos, x] = "0"

        end
        
        #find all mathches for "N" (missing data)
        indexes = [ i for (i, element) in enumerate(snpMatrix[:, x]) if occursin("N", element) ]

        #looping through and altering all of the indexes 
        for pos in indexes
            snpMatrix[pos, x] = "."

        end

        #finding all the matches for the alt calls 
        if occursin(",", calls) == true
            calls_list = split(calls, ",")

            for call in eachindex(calls_list)
                #pulling out the pattern to match
                pattern = calls_list[call]

                #use list comprehension to find all of the matches to the call  
                indexes = [ i for (i, element) in enumerate(snpMatrix[:, x]) if occursin(pattern, element) ]

                #looping through and altering all of the indexes 
                for pos in indexes
                    snpMatrix[pos, x] = string(call)

                end
            end

        else

            indexes = [ i for (i, element) in enumerate(snpMatrix[:, x]) if occursin(calls, element) ]

            #looping through and altering all of the indexes 
            for pos in indexes
                snpMatrix[pos, x] = "1"

            end
        end
    end

    #flipping matrix back to original oriantation 
    snpMatrix = permutedims(snpMatrix)

    #converting the matrix to a table
    if quotes_around_genome_names == true
        genome_names = [ "'" * i * "'" for i in names(input_table)[start_pos:ncol(input_table)] ]

        genome_snps = DataFrame(snpMatrix, genome_names)

    else
        genome_snps = DataFrame(snpMatrix, names(input_table)[start_pos:ncol(input_table)])

    end

    #merging the required info and genome snp info into the vcf file table 
    vcf_data = hcat(manditory_cols, genome_snps)

    #creating the VCF file meta data for the file header
    metainfo = ["##fileformat=VCFv4.1",
                "##contig=<ID=$chromosome,length=$genome_size>",
                """##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"""]

    #writing the results to file 
    #writing the header 
    open(output_file, "w") do file
        # Write metainfo to the file
        for x in metainfo
            write(file, x, "\n")

        end
    end

    #write the vcf table to file
    CSV.write(output_file, 
              delim = "\t", 
              writeheader = true, 
              append = true, 
              vcf_data)

end


#function to find snp distances 
function finding_snp_dist(;alignment::String, outpath::String)
    #defining the command to run the Iqtree 
    command = pipeline(`snp-dists -q $(alignment)`, 
                        stdout = "$(outpath)/snp-dist_run.tsv",
                        stderr = "$(outpath)/error_messages/snp-dist_run.errs.txt")

    #creating the error directory 
    if ispath("$(outpath)/error_messages") == false
        mkpath("$(outpath)/error_messages")

    end

    #attempt and use a try-catch block to catch any errors 
    try
        run(command)

    catch exception
        println("\n \t * problem encountered while generating SNP distances table: \n \n \t Exception: $exception")
        
    end
end


########################## defining the main function ##########################

function main()
    #importing varibles passed from the submission script as a dict 
    parsed_args = parse_commandline()

    #setting the base directory for the script
    baseDir::String = "$(parsed_args["output_dir"])/SNP_filtering_pipeline_output"

    #checking if the output directory already exists or not
    if ispath(baseDir) == false
        mkpath(baseDir)
    end

    #importing the metadata table and SNP table 
    metadata_table = DataFrame(CSV.File(parsed_args["Metadata_table"], 
                                        delim = "\t"))
    SNP_table = DataFrame(CSV.File(parsed_args["multivcfanalyzer_SNP_table"], 
                                   delim = "\t"))


    #### generating coverage table 
    println("\n building coverage table... \n")

    #creating a the output filepath if needed 
    outpath::String = "$(baseDir)/coverage_data" 

    if ispath(outpath) == false 
	    mkpath(outpath)

	    cov_data = cov_table(bam_file_data = metadata_table,
				 SNP_table = SNP_table,
				 outpath = outpath,
				 genome_len = 4653727)

    else
	    cov_data = "$(outpath)/coverage_table.tsv"

    end



    println("\n ...finished \n")

    
    #### perfroming SNP filtering  
    println("\n performing SNP filtering... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/filt_multiVCFAnalyzer_table" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    filt_snpTable, genomes_to_drop = SNP_filtering_workflow(SNP_data = SNP_table,
                                                            coverage_data = cov_data,
                                                            metadata = metadata_table)

    #exporting filtered table for future ref
    CSV.write("$(outpath)/filtered_snp_table.tsv",
              delim = "\t", 
              filt_snpTable)


    println("\n ...finished \n")


    #### masking SNPs that fail from the alignment  
    println("\n masking SNPs that failed filters... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/masked_alignment" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    bases_to_be_masked = sites_to_be_masked(filtered_SNP_table = filt_snpTable,
                                            SNP_table = SNP_table, 
                                            full_alignment = false)

    mask_alignment(masking_table = bases_to_be_masked,
                   alignment = parsed_args["MSA_file"],
                   outpath = outpath,
                   full_alignment = false)

    if length(genomes_to_drop) < 1
        masked_alignment = "$(outpath)/masked_snpAlignment.fasta"

    else
    
        dropping_genomes_from_alignment(alignment = "$(outpath)/masked_snpAlignment.fasta", 
					genomes = convert.(String, genomes_to_drop),
                                        outpath = outpath)
        
        rm("$(outpath)/masked_snpAlignment.fasta")

        masked_alignment = "$(outpath)/masked_snpAlignment_with_dropped_genomes.fasta"

    end


    println("\n ...finished \n")


    #### generating the first tree 
    println("\n generating first tree... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/trees/first_tree" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    first_tree_file = tree_building(alignment = masked_alignment, 
                                    model = parsed_args["Tree_model"],
                                    outpath = outpath,
                                    name = "first_tree")


    println("\n ...finished \n")


    #### identifying homoplasic sites 
    println("\n finding homoplasic sites... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/homoplasic_sites" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    filt_snpTable_no_homoplasys = finding_homoplaysies(alignment = masked_alignment, 
                                                       tree_file = first_tree_file, 
                                                       snpTable = filt_snpTable,
                                                       outpath = outpath)


    println("\n ...finished \n")


    #### generating masked alignment and VCF file
    println("\n generating new masked alignment and VCF file... \n")

    ##exportin snp table

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/final_output/filt_multiVCFAnalyzer_table" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    #exporting filtered table for future ref
    CSV.write("$(outpath)/filtered_snp_table_no_homoplasys.tsv",
              delim = "\t", 
              filt_snpTable_no_homoplasys)


    ##exporting masked alignment

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/final_output/masked_alignment" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    bases_to_be_masked = sites_to_be_masked(filtered_SNP_table = filt_snpTable_no_homoplasys,
                                            SNP_table = SNP_table, 
                                            full_alignment = false)

    mask_alignment(masking_table = bases_to_be_masked,
                   alignment = parsed_args["MSA_file"],
                   outpath = outpath,
                   full_alignment = false)

    if length(genomes_to_drop) < 1
        masked_alignment = "$(outpath)/masked_snpAlignment.fasta"

    else
    
        dropping_genomes_from_alignment(alignment = "$(outpath)/masked_snpAlignment.fasta", 
					genomes = convert.(String, genomes_to_drop),
                                        outpath = outpath)
        
        rm("$(outpath)/masked_snpAlignment.fasta")

        masked_alignment = "$(outpath)/masked_snpAlignment_with_dropped_genomes.fasta"

    end


    ##exporting VCF file
    #creating a the output filepath if needed 
    outpath = "$(baseDir)/final_output/VCF_file" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end


    snpTable_to_VCF(input_table = filt_snpTable_no_homoplasys, 
                    start_pos = 3,
                    chromosome = parsed_args["chromosome"], 
                    genome_size = parsed_args["genome_length"], 
                    quotes_around_genome_names = false,
                    output_file = "$(outpath)/filtered_snp_table_no_homoplasys.vcf")


    println("\n ...finished \n")


    #### generating the final tree  
    println("\n generating final tree... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/final_output/tree" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    final_tree_file = tree_building(alignment = masked_alignment, 
                                    model = parsed_args["Tree_model"],
                                    outpath = outpath,
                                    name = "final_tree")


    println("\n ...finished \n")


    #### generating SNP distances table  
    println("\n generating SNP distances table... \n")

    #creating a the output filepath if needed 
    outpath = "$(baseDir)/final_output/snp_dists" 

    if ispath(outpath) == false 
        mkpath(outpath)

    end

    finding_snp_dist(alignment = masked_alignment, 
                     outpath = outpath)


    println("\n ...finished \n")


    println("\n --------------------------------------- pipeline complete --------------------------------------- \n")

end

main()

