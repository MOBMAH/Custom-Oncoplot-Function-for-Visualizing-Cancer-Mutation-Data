source("functions.R")

my_oncoplot <- function(maf_file, top = 20, show_sample_names = FALSE)
{
  mutation_color <- data.frame(
    mutation = c("Frame_Shift_Del",
                 "Frame_Shift_Ins",
                 "In_Frame_Del",
                 "In_Frame_Ins",
                 "Missense_Mutation",
                 "Nonsense_Mutation",
                 "Nonstop_Mutation",
                 "Splice_Site",
                 "Translation_Start_Site"),
    color = c("blue",
              "purple",
              "yellow",
              "brown",
              "green",
              "red",
              "violet",
              "orange",
              "cyan"))
              
  snp_color <- data.frame(snp = c("C>A", "G>T", "C>G", "G>C", "C>T", "G>A", "T>C", "A>G", "T>A", "A>T", "T>G", "A>C"),
                          color = c("blue", "blue", "purple", "purple", "red", "red", "yellow", "yellow", "green", "green", "orange", "orange"),
                          n = c(6, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1))

  maf_file <- maf_file(maf_file, mutation_color)
  freq_table <- freq_table(maf_file, top)
  score_table <- score_table(maf_file, freq_table, top)
  tmb <- max(score_table$n)
  
  gene_mutation <- main_plot(maf_file, freq_table, score_table, top, mutation_color)
  plot_text(maf_file, freq_table, score_table, top, show_sample_names)
  
  right_plot(freq_table, score_table, top, mutation_color, gene_mutation)
  top_plot(maf_file, score_table, top, tmb, mutation_color)
  bottom_plot(maf_file, score_table, tmb, top, show_sample_names, snp_color)
  plot_legend(maf_file, score_table, top, tmb, show_sample_names, mutation_color, snp_color)
}


















