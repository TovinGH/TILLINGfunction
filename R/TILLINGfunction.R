#' Simulates TILLING experiment. Mutates imported genome and then checks for desired sequence
#'
#' @param genome_file path to genome to be modified
#' @param target_gene_sequence path to target sequence
#'
#' @param A_to_T_AVG average A_to_T mutations set for simulation (used to calculate normal dist.)
#' @param G_to_C_AVG ditto but for G_to_C
#' @param num_insertion_AVG ditto but for number of insertions
#' @param len_insertion_AVG ditto but for insertion length
#' @param num_invert_AVG ditto but for inversion count
#' @param inversion_len_AVG ditto but for inversion length
#' @param num_deletion_AVG ditto but for number of deletions
#' @param len_deletion_AVG ditto but for length of deletions
#'
#' @param A_to_T_SD Standard deviation for A_to_T mutations (used to calculate normal dist.)
#' @param G_to_C_SD ditto but for G_to_C
#' @param num_insertion_SD ditto but for number of insertions
#' @param len_insertion_SD ditto but for insertion length
#' @param num_invert_SD ditto but for inversion count
#' @param inversion_len_SD ditto but for inversion length
#' @param num_deletion_SD ditto but for number of deletions
#' @param len_deletion_SD ditto but for length of deletions
#' @return Returns mutated genome and matchPattern result for target sequence
#' @export
simple_mut_sim <- function(
    genome_file, target_gene_sequence, A_to_T_AVG = 50, A_to_T_SD = 10,
    G_to_C_AVG = 50, G_to_C_SD = 10, num_insertion_AVG = 20, num_insertion_SD = 5,
    len_insertion_AVG = 20, len_insertion_SD = 5, num_invert_AVG = 5, num_invert_SD = 1,
    inversion_len_AVG = 10, inversion_len_SD = 2, num_deletion_AVG = 5, num_deletion_SD = 1,
    len_deletion_AVG = 10, len_deletion_SD = 2
    ) {
chrom_seq<-readLines(genome_file)

#remove lines that are headers for fasta files by eliminating lines with ">"
chrom_seq<- grep(">", chrom_seq, value = TRUE, invert = TRUE)
chrom_seq<-paste0(chrom_seq, collapse = "")
chrom_seq<-Biostrings::DNAString(chrom_seq)
A_positions<-Biostrings::matchPattern("A", chrom_seq, max.mismatch=0, min.mismatch=0, with.indels=FALSE, fixed=TRUE, algorithm="auto")
#collapse position object to just one number for each position
A_positions<-Biostrings::start(A_positions)
G_positions<-Biostrings::matchPattern("G", chrom_seq, max.mismatch=0, min.mismatch=0, with.indels=FALSE, fixed=TRUE, algorithm="auto")
#collapse position object to just one number for each position
G_positions<-Biostrings::start(G_positions)

chrom_len<-Biostrings::nchar(chrom_seq)

#other types of SNPs can be added, but the most common ones for EMS were prioritized here
#amounts are determined by normal dist. code also ensures that a non negative number is chosen
A_to_T_amount<-max(0, round(stats::rnorm(1, mean = A_to_T_AVG, sd = A_to_T_SD)))
#choose locations for A to T SNPs
A_to_T_locations<-sample(A_positions, size=A_to_T_amount, replace=FALSE)
#now replace the letters at these locations
chrom_seq<-Biostrings::replaceLetterAt(chrom_seq, at = A_to_T_locations, letter=rep("T", times=A_to_T_amount), verbose = TRUE)

G_to_C_amount<-max(0, round(stats::rnorm(1, mean = G_to_C_AVG, sd = G_to_C_SD)))
#choose locations for A to T SNPs
G_to_C_locations<-sample(G_positions, size=G_to_C_amount, replace=FALSE)
#now replace the letters at these locations
chrom_seq<-Biostrings::replaceLetterAt(chrom_seq, at = G_to_C_locations, letter=rep("C", times=G_to_C_amount), verbose = TRUE)

#now select length from normal distribution
insertions_amount<-max(1, round(stats::rnorm(1, mean = num_insertion_AVG, sd = num_insertion_SD)))

#set insertion locations
insert_locations<-sample(1:chrom_len, size = insertions_amount)
insert_locations<-sort(insert_locations, decreasing = TRUE)
#create vector to sample from to create sequence for insertions
nucleotides<-c("A", "T", "G", "C")
for (i in 1:insertions_amount) {
  latest_insertion_size<-max(1, round(stats::rnorm(1, mean = len_insertion_AVG, sd = len_insertion_SD)))
  latest_insertion<-Biostrings::DNAString(paste0(sample(nucleotides, size=latest_insertion_size, replace = TRUE), collapse = ""))
  chrom_seq<-Biostrings::replaceAt(chrom_seq, at = insert_locations[i], value=latest_insertion)
}

chrom_len<-Biostrings::nchar(chrom_seq)

#Note: EMS usually doesn't create inversions, but this allows code to be flexible for other TILLING experiments
#select inversion quantity from normal distribution
inversions_amount<-max(0, round(stats::rnorm(1, mean = num_invert_AVG, sd = num_invert_SD)))
#create vector of locations for inversions
invert_locations<-sample(1:chrom_len, size = inversions_amount)
invert_locations<-sort(invert_locations, decreasing = TRUE)
for (i in 1:inversions_amount) {
# Generate random length on normal dist
Invert_lens <- max(1, round(stats::rnorm(1, mean = inversion_len_AVG, sd = inversion_len_SD)))

#extract and invert sequences
sequences_for_inversion<-Biostrings::extractAt(chrom_seq, at = c(invert_locations[i], min((invert_locations[i] + Invert_lens), chrom_len)))
inverted_sequences<-Biostrings::reverse(sequences_for_inversion)

#replace the original sections with their inverted counterpart
chrom_seq<-Biostrings::replaceAt(chrom_seq, at = c(invert_locations[i], min((invert_locations[i] + Invert_lens), chrom_len)), value=inverted_sequences)

}

deletions_amount<-max(0, round(stats::rnorm(1, mean = num_deletion_AVG, sd = num_deletion_SD)))

del_locations<-sample(1:chrom_len, size = deletions_amount)
del_locations<-sort(del_locations, decreasing = TRUE)

# Generate all random lengths
all_lens <- max(1, round(stats::rnorm(deletions_amount, mean = len_deletion_AVG, sd = len_deletion_SD)))

# Create a vector of ranges to delete
del_ranges <- IRanges::IRanges(start = del_locations, end = del_locations + all_lens)
#replace chosen regions with null
chrom_seq <- Biostrings::replaceAt(chrom_seq, at = del_ranges, value = "")

#now extract and clean and reformat desired sequence(BAR gene is example here)
gene_seq<-readLines(target_gene_sequence)
#remove lines that are headers for fasta files by eliminating lines with ">"
gene_seq<- grep(">", gene_seq, value = TRUE, invert = TRUE)
gene_seq<-Biostrings::DNAString(paste0(gene_seq, collapse = ""))
return(list(Biostrings::matchPattern(gene_seq, chrom_seq, max.mismatch=0, min.mismatch=0, with.indels=FALSE, fixed=TRUE, algorithm="auto"), chrom_seq))
}
