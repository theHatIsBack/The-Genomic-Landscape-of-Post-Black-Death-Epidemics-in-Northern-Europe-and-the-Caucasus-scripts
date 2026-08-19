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


########################### functions to create table ##########################

#example function to convert the pileup files into a SNP table 
function pileup_to_SNPTable(;table::DataFrame, input_dir::String, genome_size::Int64)
    #finding all the files in the input_dir
    files = readdir(input_dir)

    #using pattern matching to find only those files that we want
    pattern = Regex(join(table.Genome_ID, "|"))
    filtered_files = filter(file -> occursin(pattern, file), files)

    #creating table to store data
    output_table = DataFrame(hcat(1:genome_size, 
                                  reshape(repeat(["N"], (genome_size * length(filtered_files))), 
                                          genome_size, 
                                          length(filtered_files))),
                                  vcat("Pos", filtered_files))

    #split column indices among threads
    col_indices = 2:length(names(output_table))  #skip "Pos" column
    ncols = length(col_indices)

    #create a thread-safe progress bar
    p = Progress(ncols, desc = "populating nucleotide table...")

    #generating the full table
    Threads.@threads for i in 1:ncols
        x = col_indices[i]
        colname = names(output_table)[x]

        #importing the calls for the genome 
        pileup_data = DataFrame(CSV.File("$(input_dir)/$colname", delim = "\t"))

        #filter ambiguous calls or indels
        filter!(:Alt => n -> occursin(r"[ATGC]", n), pileup_data)

        #create a local column vector to avoid writing to shared DataFrame
        local_column = fill("N", genome_size)
        for row in eachrow(pileup_data)
            local_column[row.Pos] = row.Alt
        end

        #safely write the column back to the shared DataFrame
        output_table[!, x] = local_column

        next!(p)
    end

    #creating the SNP table 
    #rotating the table
    calls_across_samples = Matrix(permutedims(output_table[:, 2:end]))

    index = Vector{Int64}()
    @showprogress desc = "generating SNP table..." for x in eachindex(calls_across_samples[1, :])
        #pull out each column of the Matrix and find the unique values
        characters = unique(calls_across_samples[:, x])

        #Using list comprehension and regex to find the indices of all "N" and "." in the list 
        missing_char = [ i for (i, item) in enumerate(characters) if occursin(r"N", item) ]

        #removing those matches from the characters list 
        deleteat!(characters, missing_char)

        if length(characters) > 1
            push!(index, x)

        end
    end

    return output_table[index, :]

end



