################################################################################
#
# assigning mutations to nodes  
# y. pestis project  
# Cameron Ferguson, 07-01-26 
#
################################################################################

########################## preparing the workspace #############################

#importing the required libraries 
library(ape)
library(treeio)
library(ggtree)
library(stringr)
library(ggplot2)
library(phangorn)
library(phytools)
library(ggnewscale)
library(data.table)
library(ggtreeExtra)

#setting the working directory
setwd('/Users/cameronferguson/Documents/PhD/y_pestis/finding_diagnositic_SNPs')


##################### importing tree and cleaning up data ######################

tree <- read.newick("/Users/cameronferguson/Documents/PhD/y_pestis/SNP_filtering_pipeline_output/final_output/tree/input_tree.nwk")
u_tree <- unroot(tree)

#name internal nodes if they aren't named
if (is.null(u_tree$node.label)) {
   Ntip  <- length(u_tree$tip.label)
   Nnode <- u_tree$Nnode
   u_tree$node.label <- paste0("Node_", seq(Ntip + 1, Ntip + Nnode))
}

#importing mutation data
#mutations_data <- fread("new_SNP_table.tsv", sep = "\t")
mutations_data <- fread("new_SNP_table_with_indels_simp.tsv", sep = "\t")

og <- data.table("outgroup-ypseudo-IP32953" = replicate(nrow(mutations_data), "N"))
mut_data_t <- cbind(mutations_data, og)

mut_data_t <- transpose(mut_data_t, 
                        keep.names = "Samples", 
                        make.names = "Pos")

mut_data_t <- mut_data_t[match(u_tree$tip.label, mut_data_t$Samples), ,] 

char_matrix <- as.matrix(mut_data_t[, -1])
rownames(char_matrix) <- mut_data_t$Samples


##################### chunking and running ASR on our data #####################

chunk_size <- 3 
site_chunks <- split(seq_len(ncol(char_matrix)), ceiling(seq_len(ncol(char_matrix)) / chunk_size))

results <- lapply(site_chunks, function(cols) {
   
   submat <- char_matrix[, cols, drop=FALSE]
   chunk_levels <- unique(as.vector(submat))
   pd_chunk <- as.phyDat(submat, 
                         type = "USER", 
                         levels = chunk_levels)
   
   ancestral.pars(u_tree, 
                  pd_chunk, 
                  type = "MPR")
})

#function to convert a single chunk to a character matrix
process_chunk <- function(chunk) {
   
   levs <- attr(chunk, "levels")
   
   matrix_out <- do.call(rbind, lapply(chunk, function(x) {
      levs[apply(x, 1, which.max)]
   
   }))
   
   return(matrix_out)

}

#combine all chunks column-wise
all_anc_states <- do.call(cbind, lapply(results, process_chunk))

#assign node names so you know which row is which
node_names <- names(results[[1]])
rownames(all_anc_states) <- node_names


###################### mapping mutations back to branches ######################

#prepare a list to store results
mutation_list <- list()

#get the edge matrix (row 1 is parent node index, row 2 is child node index)
edges <- u_tree$edge

for(i in 1:nrow(edges)) {
   parent_idx <- edges[i, 1]
   child_idx  <- edges[i, 2]
   
   parent_name <- rownames(all_anc_states)[parent_idx]
   child_name  <- rownames(all_anc_states)[child_idx]
   
   # Compare sequences
   parent_seq <- all_anc_states[parent_idx, ]
   child_seq  <- all_anc_states[child_idx, ]
   
   # Identify positions where they differ
   mut_pos <- which(parent_seq != child_seq)
   
   if(length(mut_pos) > 0) {
      mutation_list[[i]] <- data.frame(parent_node = parent_name,
                                       child_node = child_name,
                                       snp_position = mutations_data$Pos[mut_pos], 
                                       from = parent_seq[mut_pos],
                                       to = child_seq[mut_pos],
                                       stringsAsFactors = FALSE)
   }
}

#combine all branches into one big table
all_mutations_table <- do.call(rbind, mutation_list)

#removing all of the from "N"'s or to "N"'s
filtered_mutations <- all_mutations_table[all_mutations_table$from == "." & all_mutations_table$to != "N", ]

#view the first few rows
head(filtered_mutations)

#exporting the tree
write.table(filtered_mutations, 
            "assigned_mutations.tsv", 
            sep = "\t", 
            quote = FALSE, 
            row.names = FALSE)


########################## creating a map of the tree ##########################

#creating a function to find the index of the tipnames 
tipIndex <- function(tree) {
   index <- 1
   tips <- c()
   
   for (x in 1:length(tree$edge[,2])) {
      if (isTip(tree, tree$edge[,2][x]) == T) {
         tips <- append(tips, index)
         index <- index + 1
         
      } else {
         tips <- append(tips, NA)
         
      }
   }
   
   return(tips)
}

#creating an index on the nodes
edge <- data.table(parent = u_tree$edge[,1], 
                   node = u_tree$edge[,2],
                   edge_num = 1:nrow(u_tree$edge), 
                   edge_length = u_tree$edge.length,
                   tipname_index = tipIndex(u_tree))

#plotting tree with node labels 
ggtree(u_tree) + geom_text(aes(label=node), hjust=-.3)

#The following nodes are linked to PS: 369, 373, 374, 375, 427, 376, 377, 378
#Node names are "Node_" followed by the node number 


################# extracting the mutations assigned to PS Nodes ################

PS_mutations <- filtered_mutations[filtered_mutations$parent_node == "Node_373" | filtered_mutations$parent_node == "Node_378"
                                   | filtered_mutations$parent_node == "Node_374" | filtered_mutations$parent_node == "Node_375"
                                   | filtered_mutations$parent_node == "Node_427" | filtered_mutations$parent_node == "Node_376"
                                   | filtered_mutations$parent_node == "Node_377" | filtered_mutations$parent_node == "Node_372", ]

#pulling out the PS samples 
cols <- c("Pos", "CB045", "Bolgar2370", "Ber45", "LUN132", "KRA004", "Ber37", "KRA018")
PS_match <- mutations_data[, ..cols]

#converting to data.table
PS_mutations <- data.table(PS_mutations)

#for each mutation calculate the proportion of times it appears in the group
mut_proportions <- unlist(lapply(1:nrow(PS_mutations), function(x){
   #pulling out the row
   row <- PS_match[match(PS_mutations$snp_position[x], PS_match$Pos), ,]
   
   #counting how many times the mutations appears 
   count <- sum(unlist(lapply(row, function(r){
      for (y in r) {
         if (y == PS_mutations$to[x]) {
            return(1)
            
         } else {
            return(0)
            
         } 
      }
   })))
   
   #returning the proportion
   return(count / (ncol(row) - 1))
   
}))

#adding to the table
PS_mutations$proportion_of_samples <- mut_proportions

#filtering table for hits with a proportion of >0.5
shared_hits <- PS_mutations[proportion_of_samples > 0.5,,] 


################# extracting the mutations assigned to BD Nodes ################

BD_mutations <- filtered_mutations[filtered_mutations$parent_node == "Node_358" | filtered_mutations$parent_node == "Node_359"
                                   | filtered_mutations$parent_node == "Node_360" | filtered_mutations$parent_node == "Node_361"
                                   | filtered_mutations$parent_node == "Node_362" | filtered_mutations$parent_node == "Node_363"
                                   | filtered_mutations$parent_node == "Node_364" | filtered_mutations$parent_node == "Node_365" 
                                   | filtered_mutations$parent_node == "Node_366" | filtered_mutations$parent_node == "Node_367"
                                   | filtered_mutations$parent_node == "Node_368" | filtered_mutations$parent_node == "Node_369"
                                   | filtered_mutations$parent_node == "Node_370" | filtered_mutations$parent_node == "Node_371", ]

#finding any mutations assigned to LAI009
LAI_muts <- filtered_mutations[filtered_mutations$parent_node == "Node_357" & filtered_mutations$child_node == "Node_358", ]

#adding them to the table
BD_mutations <- rbind(BD_mutations, LAI_muts)

#pulling out the PS samples 
cols <- c("Pos", "LUN252", "LUN124", "LUN106", "LUN105", "OSL1", "G.16", "NAB003", "London_8124_8291_11972", 
          "TRP002", "BEN002","BEN001", "G.25Bx98", "Barcelona_3031", "LAI009")
BD_match <- mutations_data[, ..cols]

#converting to data.table
BD_mutations <- data.table(BD_mutations)

#for each mutation calculate the proportion of times it appears in the group
mut_proportions <- unlist(lapply(1:nrow(BD_mutations), function(x){
   #pulling out the row
   row <- BD_match[match(BD_mutations$snp_position[x], BD_match$Pos), ,]
   
   #counting how many times the mutations appears 
   count <- sum(unlist(lapply(row, function(r){
      for (y in r) {
         if (y == BD_mutations$to[x]) {
            return(1)
            
         } else {
            return(0)
            
         } 
      }
   })))
   
   #returning the proportion
   return(count / (ncol(row) - 1))
   
}))

#adding to the table
BD_mutations$proportion_of_samples <- mut_proportions

#filtering table for hits with a proportion of >0.5
BD_shared_hits <- BD_mutations[proportion_of_samples > 0.5,,] 


################ converting compressed indels back to originals ################

#import original table
og_mut_data <- fread("flt_mutation_table.tsv", sep = "\t")

#creating function to expand the indels
expand_indels <- function(df){
   for (r in 1:nrow(df)) {
      if (df$to[r] == "+") {
         #pulling out the node number from the node name
         if (grepl("Node_", df$child_node[r], fixed = TRUE)) { 
            node_num <- str_extract(df$child_node[r], "[0-9]+") |> as.integer() 
            
         } else {
            node_num <- str_extract(df$parent_node[r], "[0-9]+") |> as.integer()
            
         }
         
         #changing the behavior here so that if we encounter the case of from:node to:tip 
         #we wont just get one tip, instead we move up on level and go from there but the 
         #normal behavior is unchanged
         
         #grab the node and find the next 10 tips that are desendents of that node 
         index <- 2
         tip_names <- c("Pos")
         
         #queue of nodes to explore
         queue <- node_num  
         
         while (length(tip_names) < 11 && length(queue) > 0) {
            #pop the first node
            current <- queue[1]
            queue <- queue[-1]
            
            #get its children
            if (isTip(u_tree, current) == TRUE) {
               child_nodes <- current
               
            } else {
               child_nodes <- child(u_tree, current)
               
            }
            
            #classify children
            is_tip <- vapply(child_nodes, function(x) isTip(u_tree, x), logical(1))
            
            #handle tips
            if (any(is_tip)) {
               for (ch in child_nodes[is_tip]) {
                  
                  #find the row in the edge table
                  row <- edge[edge$node == ch, ]
                  
                  #append tip name
                  tip_names[index] <- u_tree$tip.label[row$tipname_index]
                  index <- index + 1
                  
                  if (length(tip_names) >= 11)
                     break
                  
               }
            }
            
            #handle internal nodes 
            internal_children <- child_nodes[!is_tip]
            if (length(internal_children) > 0) {
               queue <- c(queue, internal_children)
               
            }
         }
         
         #pulling out just the cols we need
         subseet_table <- og_mut_data[, ..tip_names,]
         pos_calls_tb <- subseet_table[Pos == df$snp_position[r],,]
         pos_calls <- as.factor(unlist(lapply(2:ncol(pos_calls_tb), function(x){ pos_calls_tb[,..x,] })))
         
         #creating a table with the insertion data 
         insertions <- levels(pos_calls)[grepl("+", levels(pos_calls), fixed = TRUE)]
         count <- unlist(lapply(insertions, function(x){ sum(pos_calls == x) }))
         insertions_df <- data.frame(insertions = insertions, count = count)
         
         #pulling out the insertion with the majority call
         call_df <- insertions_df[which.max(insertions_df$count), ]
         
         df$to[r] <- call_df$insertions
         
      } else if (df$to[r] == "-") {
         #pulling out the node number from the node name
         if (grepl("Node_", df$child_node[r], fixed = TRUE)) { 
            node_num <- str_extract(df$child_node[r], "[0-9]+") |> as.integer() 
            
         } else {
            node_num <- str_extract(df$parent_node[r], "[0-9]+") |> as.integer()
            
         }
         
         #grab the node and find the next 10 tips that are desendents of that node 
         index <- 2
         tip_names <- c("Pos")
         
         #queue of nodes to explore
         queue <- node_num  
         
         while (length(tip_names) < 11 && length(queue) > 0) {
            #pop the first node
            current <- queue[1]
            queue <- queue[-1]
            
            #get its children
            if (isTip(u_tree, current) == TRUE) {
               child_nodes <- current
               
            } else {
               child_nodes <- child(u_tree, current)
               
            }
            
            #classify children
            is_tip <- vapply(child_nodes, function(x) isTip(u_tree, x), logical(1))
            
            #handle tips
            if (any(is_tip)) {
               for (ch in child_nodes[is_tip]) {
                  
                  #find the row in the edge table
                  row <- edge[edge$node == ch, ]
                  
                  #append tip name
                  tip_names[index] <- u_tree$tip.label[row$tipname_index]
                  index <- index + 1
                  
                  if (length(tip_names) >= 11)
                     break
                  
               }
            }
            
            #handle internal nodes 
            internal_children <- child_nodes[!is_tip]
            if (length(internal_children) > 0) {
               queue <- c(queue, internal_children)
            
            }
         }
         
         #pulling out just the cols we need
         subseet_table <- og_mut_data[, ..tip_names,]
         pos_calls_tb <- subseet_table[Pos == df$snp_position[r],,]
         pos_calls <- as.factor(unlist(lapply(2:ncol(pos_calls_tb), function(x){ pos_calls_tb[,..x,] })))
         
         #creating a table with the insertion data 
         dels <- levels(pos_calls)[grepl("-", levels(pos_calls), fixed = TRUE)]
         count <- unlist(lapply(dels, function(x){ sum(pos_calls == x) }))
         dels_df <- data.frame(dels = dels, count = count)
         
         #pulling out the insertion with the majority call
         call_df <- dels_df[which.max(dels_df$count), ]
         
         df$to[r] <- call_df$dels
         
      }
   }
   
   return(df)
   
}

BD_shared_hits <- expand_indels(BD_shared_hits)
shared_hits <- expand_indels(shared_hits)

#updating proportions for the expanded indels
cols <- c("Pos", "LUN252", "LUN124", "LUN106", "LUN105", "OSL1", "G.16", "NAB003", "London_8124_8291_11972", 
          "TRP002", "BEN002","BEN001", "G.25Bx98", "Barcelona_3031", "LAI009")
BD_match <- og_mut_data[, ..cols]

BD_shared_hits$proportion_of_samples <- unlist(lapply(1:nrow(BD_shared_hits), function(x){
   #pulling out the row
   row <- BD_match[match(BD_shared_hits$snp_position[x], BD_match$Pos), ,]
   
   #counting how many times the mutations appears 
   count <- sum(unlist(lapply(row, function(r){
      for (y in r) {
         if (y == BD_shared_hits$to[x]) {
            return(1)
            
         } else {
            return(0)
            
         } 
      }
   })))
   
   #returning the proportion
   return(count / (ncol(row) - 1))
   
}))

cols <- c("Pos", "CB045", "Bolgar2370", "Ber45", "LUN132", "KRA004", "Ber37", "KRA018")
PS_match <- og_mut_data[, ..cols]

shared_hits$proportion_of_samples <- unlist(lapply(1:nrow(shared_hits), function(x){
   #pulling out the row
   row <- PS_match[match(shared_hits$snp_position[x], PS_match$Pos), ,]
   
   #counting how many times the mutations appears 
   count <- sum(unlist(lapply(row, function(r){
      for (y in r) {
         if (y == shared_hits$to[x]) {
            return(1)
            
         } else {
            return(0)
            
         } 
      }
   })))
   
   #returning the proportion
   return(count / (ncol(row) - 1))
   
}))


####################### assigning the mutations to genes #######################

#merging the data together
merged_data_df <- rbind(shared_hits, BD_shared_hits)

#importing genes table
genes <- fread("/Users/cameronferguson/Documents/GitHub/y_pestis_project/hot_region_analysis/genes_table.tsv", sep = "\t")

#finding the genes 
merged_data_df$genes <- lapply(merged_data_df$snp_position, function(x){
   gene <- genes[HR_start <= x & HR_end >= x,, ]
   
   return(gene$HR_ID)
   
})

#exporting combined BD and PS mutations
fwrite(merged_data_df, 
       "BD_and_PS_assgined_muts.tsv", 
       quote = FALSE, 
       sep = "\t")


############# finding all mutations on path between gp node and PS #############

#finding all the nodes that link the two nodes
gp_to_PS <- nodepath(u_tree, 
                     from = 355, 
                     to = 113)

dt <- data.table(parent_node   = character(),
                 child_node    = character(),
                 snp_position  = integer(),
                 from = character(),
                 to = character())

for (x in gp_to_PS) {
   dt <- rbind(dt, filtered_mutations[filtered_mutations$parent_node == paste0("Node_", x), ])
   
}

cols <- c("Pos", "LUN252", "LUN124", "LUN106", "LUN105", "OSL1", "G.16", "NAB003", "London_8124_8291_11972", 
          "TRP002", "BEN002","BEN001", "G.25Bx98", "Barcelona_3031", "LAI009", "CB045", "Bolgar2370", "Ber45", 
          "LUN132", "KRA004", "Ber37", "KRA018", "BSK001")
gp_match <- mutations_data[, ..cols]

#converting to data.table
gp_mutations <- dt

#for each mutation calculate the proportion of times it appears in the group
mut_proportions <- unlist(lapply(1:nrow(gp_mutations), function(x){
   #pulling out the row
   row <- gp_match[match(gp_mutations$snp_position[x], gp_match$Pos), ,]
   
   #counting how many times the mutations appears 
   count <- sum(unlist(lapply(row, function(r){
      for (y in r) {
         if (y == gp_mutations$to[x]) {
            return(1)
            
         } else {
            return(0)
            
         } 
      }
   })))
   
   #returning the proportion
   return(count / (ncol(row) - 1))
   
}))

#adding to the table
gp_mutations$proportion_of_samples <- mut_proportions

#filtering table for hits with a proportion of >0.5
gp_shared_hits <- gp_mutations[proportion_of_samples > 0.25 ,,] 

#expanding indels 
gp_shared_hits <- expand_indels(gp_shared_hits)

#finding the genes 
gp_shared_hits$genes <- lapply(gp_shared_hits$snp_position, function(x){
   gene <- genes[HR_start <= x & HR_end >= x,, ]
   
   return(gene$HR_ID)
   
})

#exporting gp to PS mutations
fwrite(gp_shared_hits, 
       "GP_to_PS_assgined_muts.tsv", 
       quote = FALSE, 
       sep = "\t")


################### plotting assignments on tree with heatmap ##################

#pulling out only the unique mutations 
unique_hits <- unique(gp_shared_hits, by = c("snp_position", "to"))

#removing psuedogenes or muts in intergeneic regions
unique_hits <- unique_hits[genes != "",,]

#pulling out just the genes we want
unique_hits <- unique_hits[genes == "pgaC" | genes == "YPO_RS10940" | genes == "YPO_RS01855",,]

#creating pres abs data for the mutations
mut_positions <- lapply(1:nrow(unique_hits), function(oh) {
   #subset rows for this SNP
   rows <- og_mut_data[Pos == unique_hits$snp_position[oh], ]
   
   #compare each element in each row to the target allele
   matches <- ifelse(is.na(match(rows, unique_hits$to[oh])), 0, 1)
   
   #finding the positions of any missing sites
   missing_sites <- ifelse(is.na(match(rows, "N")), 0, 1)
   
   #masking out any missing sites
   unlist(lapply(1:length(missing_sites), function(x){
      if (missing_sites[x] == 1) {
         NA
         
      } else {
         matches[x]
      }
   }))
   
})

#converting to a data.table
mut_positions_dt <- cbind(names(mutations_data), as.data.table(mut_positions))
setnames(mut_positions_dt, append(c("names"), unique_hits$snp_position))
mut_positions_dt <- mut_positions_dt[names != "Pos",,] #removing the first row

#creating the heatmap data
mut_positions_dt <- mut_positions_dt[match(u_tree$tip.label, mut_positions_dt$names), ,] 
mut_positions_dt$names <- u_tree$tip.label

#reodering the cols
mut_positions_dt <- mut_positions_dt[, c(1,2,4,3),]

heatmap_data <- setDF(mut_positions_dt)
row.names(heatmap_data) <- u_tree$tip.label
heatmap_data <- heatmap_data[1:nrow(heatmap_data), 2:ncol(heatmap_data)]

#convert to characters 
heatmap_data[heatmap_data >= 0.05] <- "Present"
heatmap_data[heatmap_data < 0.05] <- "Absent"

#counting number of mutations on each node
node_count <- gp_shared_hits[, .N, by = parent_node]

#creating the labels for the nodes we want
matches <- match(u_tree$node.label, node_count$parent_node)

#replace matches with counts, non‑matches with ""
u_tree$node.label <- ifelse(is.na(matches), "", node_count$N[matches])

#plotting the tree 
phy <- ggtree(u_tree, layout = "circular", size = 2)

#flipping the nodes
phy <- flip(phy, 373, 428) %>% flip(441, 460) %>% flip(463, 469)

#altering the rotation of the tree
phy <- rotate_tree(phy, -90)

#modify the data inside the ggtree object
phy$data$highlight <- phy$data$parent %in% gp_to_PS

#annotating the tree and highlightinh node path
phy <- phy + aes(color = highlight) +
   scale_color_manual(values=c("#FC4E08",
                               "#E31B1D",
                               "#1D86EE",
                               "#008A00",
                               "#E7B802",
                               "#6A3E9A",
                               "snow2",
                               "grey70", 
                               "darkred",
                               "steelblue"
                               )) +
   theme(legend.position = 'none') + 
   geom_tiplab(align = TRUE) + 
   geom_label(aes(label = label), 
              data = phy$data[!phy$data$isTip & phy$data$label != "", ], 
              size = 10,
              fill = "snow2", 
              na.rm = TRUE )

#colouring the second pandemic strains
tree_metadata <- fread('~/Documents/PhD/y_pestis/tree_building/tree_metadata_above_3x_with_outgroup.tsv',
                       sep = '\t',
                       header = T)

#match tips of tree to metadata and use to construct annotation dataframe
tree_meta_match <- tree_metadata[match(u_tree$tip.label, tree_metadata$Sample_Name), ,] 
tree_meta_match$heatmap_classificaiton <- as.factor(tree_meta_match$heatmap_classificaiton)

phy <- phy %<+% tree_meta_match + 
   geom_tiplab(aes(color = heatmap_classificaiton), 
               show.legend = FALSE,
               align = TRUE)

gheatmap(phy,
         heatmap_data,
         hjust = 1,
         font.size = 2.5,
         offset = 0.0015,
         colnames_position = "bottom",
         width = 0.3) + 
   scale_fill_manual(values = c("snow2", "orange2", "darkgrey"))


#current intended export size is 45x45


#creating a new and improved version of the figure for the main text

#plotting the tree 
phy <- ggtree(u_tree, layout = "circular", size = 2)

#flipping the nodes
phy <- flip(phy, 373, 428) %>% flip(441, 460) %>% flip(463, 469)

#altering the rotation of the tree
phy <- rotate_tree(phy, -90)

#modify the data inside the ggtree object
phy$data$highlight <- phy$data$parent %in% gp_to_PS

#annotating the tree and highlighting node path
phy <- phy + aes(color = highlight) +
   scale_color_manual(values=c("grey70", "steelblue")) +
   theme(legend.position = 'none') + 
   geom_label(aes(label = label), 
              data = phy$data[!phy$data$isTip & phy$data$label != "", ], 
              size = 10,
              fill = "snow2", 
              na.rm = TRUE )

#processing metadata
tree_metadata <- fread('~/Documents/PhD/y_pestis/tree_building/tree_metadata_above_3x_with_outgroup.tsv',
                       sep = '\t', header = T)

tree_metadata$heatmap_classificaiton <- unlist(lapply(tree_metadata$heatmap_classificaiton, function(x){ if(is.na(x) == TRUE) { "mod"} else { x }}))

#match tips of tree to metadata
tree_meta_match <- tree_metadata[match(u_tree$tip.label, tree_metadata$Sample_Name), ,] 
tree_meta_match$heatmap_classificaiton <- as.factor(tree_meta_match$heatmap_classificaiton)

#attach metadata to tree object
phy <- phy %<+% tree_meta_match 

#prepare the new classification heatmap dataframe
class_heatmap_df <- data.frame(Classification = tree_meta_match$heatmap_classificaiton)
rownames(class_heatmap_df) <- u_tree$tip.label


#plotting both heatmaps sequentialy 

phy <- gheatmap(phy,
                heatmap_data,
                hjust = 1,
                font.size = 2.5,
                offset = 0.0012,
                colnames_position = "bottom",
                width = 0.3) + 
   scale_fill_manual(values = c("darkgrey", "orange2", "snow2"), name = "Status")

phy <- phy + new_scale_fill()

phy <- gheatmap(phy,
                class_heatmap_df,
                hjust = 1,
                font.size = 2.5,
                offset = 0.000003,  
                colnames_position = "bottom",
                width = 0.1) +  
   scale_fill_manual(values=c("#FC4E08", "#E31B1D", "#1D86EE", "#008A00", "darkred", "#E7B802","snow2", "#6A3E9A")) +  # Or use scale_fill_manual if you have custom colors
   scale_color_manual(values=c("#FC4E08", "#E31B1D", "#1D86EE", "#008A00", "darkred", "#E7B802","snow2", "#6A3E9A", "grey70", "steelblue")) +
   geom_tippoint(aes(color = heatmap_classificaiton), 
               show.legend = FALSE)

phy

