################################################################################
#
# creating heatmaps for the SNP distances between black death and pestis secunda   
# y. pestis project  
# Cameron Ferguson, 11-03-24 
#
################################################################################

########################### preparing the workspace ############################

#importing the libraries I will need
using DataFrames
using CairoMakie
using Makie
using CSV

#setting the working directory
cd("/Users/cameronferguson/Documents/PhD/y_pestis/tree_building/13th_tree/")


############################ preparing the dataset #############################

#importing the dataset
snp_dist_df = DataFrame(CSV.File("./y_pestis_above_5x_with_outgroup/missingnes_0.25/snp_dists/matrix.tsv",
                                 delim = "\t"))

#creating a list of genomes 
black_death_genomes = ["LUN252", "LUN124", "LUN106", "LUN105", "OSL1", "G.16", "NAB003", "London_8124_8291_11972", "TRP002", "BEN002",
                       "BEN001", "G.25Bx98", "Barcelona_3031", "LAI009", "BSK001"]
pestis_secunda_genomes = ["CB045", "Bolgar", "Ber45", "LUN132", "KRA004", "Ber37", "KRA018"]
basal_branch_1A = ["SK25", "SK111", "NMS002", "G488", "MAL004", "G371", "A146x3011", "X52", "CLP017", "CLP015", "STA001", "LUN371", 
                   "MAL003", "LUN112", "A1480x1480", "LUN099", "LUN369U", "AHM011", "OTE001", "COL1", "LUN363U", "LUN214", "X3003", 
                   "MAN008"]

strange_branch = ["SQ8723_SQ8833_SQ8962", "MIENS268", "LAR27", "LAR8", "LAR11"]

col_pos = Vector{Int64}()
row_pos = Vector{Int64}()

#looping through the genomes
for x in black_death_genomes 
    #using list comprehension to find the col and row indexs for the genomes 
    col = [i for (i, element) in enumerate(names(snp_dist_df)) if occursin(Regex(x), element)]
    row = [i for (i, element) in enumerate(snp_dist_df[:, 1]) if occursin(Regex(x), element)]

    col_pos = vcat(col_pos, col)
    row_pos = vcat(row_pos, row)

end 

#indexing the dataframe for those positions 
filt_snp_matrix_df = snp_dist_df[row_pos, vcat(1, col_pos)]

#pestis secunda
col_pos = Vector{Int64}()
row_pos = Vector{Int64}()

#looping through the genomes
for x in pestis_secunda_genomes 
    #using list comprehension to find the col and row indexs for the genomes 
    col = [i for (i, element) in enumerate(names(snp_dist_df)) if occursin(Regex(x), element)]
    row = [i for (i, element) in enumerate(snp_dist_df[:, 1]) if occursin(Regex(x), element)]

    col_pos = vcat(col_pos, col)
    row_pos = vcat(row_pos, row)

end 

#indexing the dataframe for those positions 
secunda_snp_matrix_df = snp_dist_df[row_pos, vcat(1, col_pos)]

#basal branch 1A

col_pos = Vector{Int64}()
row_pos = Vector{Int64}()

#looping through the genomes
for x in basal_branch_1A 
    #using list comprehension to find the col and row indexs for the genomes 
    col = [i for (i, element) in enumerate(names(snp_dist_df)) if occursin(Regex(x), element)]
    row = [i for (i, element) in enumerate(snp_dist_df[:, 1]) if occursin(Regex(x), element)]

    col_pos = vcat(col_pos, col)
    row_pos = vcat(row_pos, row)

end 

#indexing the dataframe for those positions 
basal_branch_1A_snp_matrix_df = snp_dist_df[row_pos, vcat(1, col_pos)]

#pulling out info for the strangly long branch genomes
col_pos = Vector{Int64}()
row_pos = Vector{Int64}()

#looping through the genomes
for x in strange_branch 
    #using list comprehension to find the col and row indexs for the genomes 
    col = [i for (i, element) in enumerate(names(snp_dist_df)) if occursin(Regex(x), element)]
    row = [i for (i, element) in enumerate(snp_dist_df[:, 1]) if occursin(Regex(x), element)]

    col_pos = vcat(col_pos, col)
    row_pos = vcat(row_pos, row)

end 

#indexing the dataframe for those positions 
strange_branch_snp_matrix_df = snp_dist_df[row_pos, vcat(1, col_pos)]


############################# plotting the heatmap #############################

#black death

fig = Figure(fontsize = 10)
ax1 = Axis(fig[1,1],
           xticks = (1:15, [ split(x, ".unifiedgenotyper")[1] for x in names(filt_snp_matrix_df[:, 2:16]) ]), #setting the tick positions and names
           yticks = (1:15, [ split(x, ".unifiedgenotyper")[1] for x in filt_snp_matrix_df[:, 1] ]),
           xticklabelrotation = π / 3,
           xticklabelalign = (:right, :center),
           title = "Black Death genomes with BSK001")

hmap = heatmap!(ax1, Matrix(filt_snp_matrix_df[:, 2:16]))

loop_count = 2
for r in 1:15
    for c in (1 * loop_count):16
        txtcolor = filt_snp_matrix_df[r, c] < 5 ? :white : :black
        text!(ax1, 
              "$(filt_snp_matrix_df[r,c])", 
              position = (r, (c-1)),
              color = txtcolor, align = (:center, :center))
        
    end

    loop_count += 1
end

Colorbar(fig[1, 2], hmap; label = "Number of SNPs", width = 15, ticksize = 15)

fig


#exporting the Figure
#save("./y_pestis_above_5x_with_outgroup/missingnes_0.25/snp_dists/blackdeathgenomeswithBSK001.png", fig)

#pestis secunda

fig = Figure(fontsize = 10)
ax1 = Axis(fig[1,1],
           xticks = (1:7, [ split(x, ".unifiedgenotyper")[1] for x in names(secunda_snp_matrix_df[:, 2:8]) ]), #setting the tick positions and names
           yticks = (1:7, [ split(x, ".unifiedgenotyper")[1] for x in secunda_snp_matrix_df[:, 1] ]),
           xticklabelrotation = π / 3,
           xticklabelalign = (:right, :center),
           title = "Pestis Secunda genomes")

hmap = heatmap!(ax1, Matrix(secunda_snp_matrix_df[:, 2:8]))

loop_count = 2
for r in 1:7
    for c in (1 * loop_count):8
        txtcolor = secunda_snp_matrix_df[r, c] <= 1 ? :white : :black
        text!(ax1, 
              "$(secunda_snp_matrix_df[r,c])", 
              position = (r, (c-1)),
              color = txtcolor, align = (:center, :center))
        
    end

    loop_count += 1
end

Colorbar(fig[1, 2], hmap; label = "Number of SNPs", width = 15, ticksize = 15)

fig


#exporting the Figure
#save("./y_pestis_above_5x_with_outgroup/missingnes_0.25/snp_dists/pestissecundagenomes.png", fig)


#basal branch 1A

fig = Figure(fontsize = 10)
ax1 = Axis(fig[1,1],
           xticks = (1:24, [ split(x, ".unifiedgenotyper")[1] for x in names(basal_branch_1A_snp_matrix_df[:, 2:25]) ]), #setting the tick positions and names
           yticks = (1:24, [ split(x, ".unifiedgenotyper")[1] for x in basal_branch_1A_snp_matrix_df[:, 1] ]),
           xticklabelrotation = π / 3,
           xticklabelalign = (:right, :center),
           title = "Basal Branch 1A genomes")

hmap = heatmap!(ax1, Matrix(basal_branch_1A_snp_matrix_df[:, 2:25]))

loop_count = 2
for r in 1:24
    for c in (1 * loop_count):25
        txtcolor = basal_branch_1A_snp_matrix_df[r, c] < 28 ? :white : :black
        text!(ax1, 
              "$(basal_branch_1A_snp_matrix_df[r,c])", 
              position = (r, (c-1)),
              color = txtcolor, align = (:center, :center))
        
    end

    loop_count += 1
end

Colorbar(fig[1, 2], hmap; label = "Number of SNPs", width = 15, ticksize = 15)

fig


#exporting the Figure
#save("./y_pestis_above_5x_with_outgroup/missingnes_0.25/snp_dists/basalbranch1Agenomes.png", fig)


fig = Figure(fontsize = 10)
ax1 = Axis(fig[1,1],
           xticks = (1:5, [ split(x, ".unifiedgenotyper")[1] for x in names(strange_branch_snp_matrix_df[:, 2:6]) ]), #setting the tick positions and names
           yticks = (1:5, [ split(x, ".unifiedgenotyper")[1] for x in strange_branch_snp_matrix_df[:, 1] ]),
           xticklabelrotation = π / 3,
           xticklabelalign = (:right, :center),
           title = "Branch 1A2 long branch genomes")

hmap = heatmap!(ax1, Matrix(strange_branch_snp_matrix_df[:, 2:6]))

loop_count = 2
for r in 1:5
    for c in (1 * loop_count):6
        txtcolor = strange_branch_snp_matrix_df[r, c] < 28 ? :white : :black
        text!(ax1, 
              "$(strange_branch_snp_matrix_df[r,c])", 
              position = (r, (c-1)),
              color = txtcolor, align = (:center, :center))
        
    end

    loop_count += 1
end

Colorbar(fig[1, 2], hmap; label = "Number of SNPs", width = 15, ticksize = 15)

fig

#exporting the Figure
#save("./y_pestis_above_5x_with_outgroup/filters_with_0.33_missingness/snp_dist/branch1A2longbranchgenomes.png", fig)
