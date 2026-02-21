# read and tidy data
maf_file <- function(file_name, mutation_color)
{
  file_directory <- paste(getwd(), file_name, sep = "/")
  maf_file <- read.table(file = file_directory, fill = TRUE)
  colnames(maf_file) = maf_file[1, ]
  
  nonsilent_mutations <- mutation_color$mutation
  
  index <- c(1)
  
  for(i in 2:nrow(maf_file))
  {
    if(!maf_file$Variant_Classification[i] %in% nonsilent_mutations)
    {
      index <- append(index, i)
    }
  }
  
  maf_file <- maf_file[-index, ]
  rownames(maf_file) = 1:nrow(maf_file)
  # maf_file <- maf_file[!duplicated(maf_file), ]
  return(maf_file)
}





# create a data frame to sort genes based on frequency
# the scores in "count" column is going to be used for sorting samples 
freq_table <- function(maf_file, top)
{
  freq_table <- data.frame(
    gene = c(),
    percent = c())
  
  gene <- maf_file$Hugo_Symbol[1]
  percent <- 1
  barcode <- c(maf_file$Tumor_Sample_Barcode[1])
  
  for(j in 2:nrow(maf_file))
  {
    if(maf_file$Hugo_Symbol[j] == gene) 
    {
      percent <- percent + 1
      barcode <- append(barcode, maf_file$Tumor_Sample_Barcode[j])
    } else
    {
      percent <- length(unique(barcode))
      freq_table <- rbind(freq_table, data.frame(gene, percent))
      gene <- maf_file$Hugo_Symbol[j]
      percent <- 1
      barcode <- c(maf_file$Tumor_Sample_Barcode[j])
    }
  }
  
  freq_table <- rbind(freq_table, data.frame(gene, percent))
  freq_table <- freq_table[order(-freq_table$percent), ]
  rownames(freq_table) = 1:nrow(freq_table)
  for(e in 1:top) (freq_table$count[e] <- freq_table$percent[e] * 2^(top-(e-1)))
  return(freq_table)
}





# create a data frame to sort samples
score_table <- function(maf_file, freq_table, top)
{
  index <- c()
  
  for(k in 1:nrow(maf_file))
  {
    if(maf_file$Hugo_Symbol[k] %in% freq_table$gene[1:top])
    {
      index <- append(index, k)
    }
  }
  
  filtered_maf <- maf_file[index, c("Hugo_Symbol", "Tumor_Sample_Barcode")]
  filtered_maf <- filtered_maf[order(filtered_maf$Tumor_Sample_Barcode), ]
  rownames(filtered_maf) = 1:nrow(filtered_maf)
  filtered_maf <- filtered_maf[!duplicated(filtered_maf), ]
  
  score_table <- data.frame(
    sample = c(),
    score = c()
  )
  
  sample <- filtered_maf$Tumor_Sample_Barcode[1]
  score <- freq_table[which(freq_table$gene == filtered_maf$Hugo_Symbol[1]), 3]
  
  for(l in 2:nrow(filtered_maf))
  {
    if(filtered_maf$Tumor_Sample_Barcode[l] == sample)
    {
      score <- score + freq_table[which(freq_table$gene == filtered_maf$Hugo_Symbol[l]), 3]
    } else
    {
      score_table <- rbind(score_table, data.frame(sample, score))
      sample <- filtered_maf$Tumor_Sample_Barcode[l]
      score <- freq_table[which(freq_table$gene == filtered_maf$Hugo_Symbol[l]), 3]
    }
  }
  
  score_table <- rbind(score_table, data.frame(sample, score))
  score_table <- score_table[order(-score_table$score), ]
  rownames(score_table) = 1:nrow(score_table)
  
  for(s in 1:nrow(score_table))
  {
    count <- length(which(maf_file$Tumor_Sample_Barcode == score_table$sample[s]))
    score_table$n[s] <- count
  }
  
  return(score_table)
}





# draw the main plot
main_plot <- function(maf_file, freq_table, score_table, top, mutation_color)
{
  gene_mutation <- data.frame(g = c(), m = c())
  
  # temp <- maf_file[, c("Hugo_Symbol", "Tumor_Sample_Barcode")]
  # temp <- temp[duplicated(temp), ]
  # duplicated_indexes <- rownames(temp)
  
  duplicated_indexes <- rownames(maf_file[, c("Hugo_Symbol", "Tumor_Sample_Barcode")][duplicated(maf_file[, c("Hugo_Symbol", "Tumor_Sample_Barcode")]), ])
  
  plot(x = c(-top, top*112), y = c(-(top*10), top*23), type = "n", axes = FALSE, ann = FALSE)
  
  for(j in 1:top)
  {
    for(i in 1:nrow(score_table))
    {
      index <- intersect(which(maf_file$Hugo_Symbol == freq_table$gene[(top+1)-j]),
                         which(maf_file$Tumor_Sample_Barcode == score_table$sample[i]))
      mutation <- maf_file$Variant_Classification[index]
      
      ind <- index[length(index)]
      mut <- mutation[length(index)]
      
      if(length(index) != 0)
      {
        if(ind %in% duplicated_indexes)
        {
          rect(xleft = (i-1)*(top/2), xright = i*(top/2), ybottom = (j-1)*(top/2), ytop = j*(top/2), col = "black", border = NA)
          gene_mutation <- rbind(gene_mutation, data.frame(g = freq_table$gene[(top+1)-j], m = "Multi_Hit"))
        } else if(!ind %in% duplicated_indexes)
        {
          color = mutation_color$color[which(mutation_color$mutation == mut)]
          rect(xleft = (i-1)*(top/2), xright = i*(top/2), ybottom = (j-1)*(top/2), ytop = j*(top/2), col = color, border = NA)
          gene_mutation <- rbind(gene_mutation, data.frame(g = freq_table$gene[(top+1)-j], m = mut))
        }
      } else
      {
        rect(xleft = (i-1)*(top/2), xright = i*(top/2), ybottom = (j-1)*(top/2), ytop = j*(top/2), col = "gray", border = NA)
      }
    }
  }
  
  for(i in 1:nrow(score_table))
  {
    segments(i*(top/2), 0, i*(top/2), top*(top/2), col = "white", lwd = 0.25)
  }
  
  for(j in 1:nrow(freq_table))
  {
    segments(0, j*(top/2), nrow(score_table)*(top/2), j*(top/2), col = "white", lwd = 0.5)
  }
  return(gene_mutation)
}





# add annotations to the main plot
plot_text <- function(maf_file, freq_table, score_table, top, show_sample_names)
{
  selected_samples <- nrow(score_table)
  total_samples <- length(unique(maf_file$Tumor_Sample_Barcode))
  title_percent <- round((selected_samples * 100) / total_samples, digits = 2)
  
  title <- paste("Altered in ", selected_samples, " (", title_percent, "%) of ", total_samples, " samples.", sep = "")
  # text(x = (selected_samples*(top/2)) / 2, y = (top*(top/2)) + 100, title, font = 2, cex = 1.5)
  mtext(title, side = 3, line = 0, font = 2, cex = 1.5, las = 1, adj = 0.5)
  
  for(i in top:1)
  {
    gene <- freq_table$gene[(top+1)-i]
    sample_percent <- (freq_table$percent[(top+1)-i]*100) %/% total_samples
    percent <- paste(sample_percent,"%", sep = "")
    
    y <- (i * (top/2)) - (top/4)
    x <- (selected_samples*(top/2)) + (top*2)
    
    mtext(gene, side = 2, line = -2, font = 4, cex = 0.5, las = 1, at = y)
    text(x = x, y = y, percent, font = 2, cex = 0.5)
  }
  if(show_sample_names)
  {
    for(j in 1:nrow(score_table))
    {
      sample <- score_table$sample[j]
      x <- (j * (top/2)) - (top/4)
      y <- -(3*top)
      text(x = x, y = y, sample, srt = 90, font = 1, cex = 0.5)
    }
  }
}





# a bar plot to show the number of each type of mutation in a gene
right_plot <- function(freq_table, score_table, top, mutation_color, gene_mutation)
{
  x0 <- (nrow(score_table) * (top/2)) + (top*5)
  y0 <- (top * (top/2)) + (top/4)
  x1 <- x0 + (freq_table$percent[1] * (top/2))
  y1 <- y0
  
  segments(x0, y0, x1, y1, lwd = 2)
  segments(x0, y0, x0, y0+(top/4), lwd = 2)
  segments(x1, y1, x1, y1+(top/4), lwd = 2)
  
  text(x = x0+((x1-x0)/2), y = y0+(top/2), "No. of samples", font = 2, cex = 0.8)
  text(x = x0, y = y0+(top), "0", font = 2, cex = 0.8)
  text(x = x1, y = y1+(top), freq_table$percent[1], font = 2, cex = 0.8)
  
  for(g in top:1)
  {
    x0 <- (nrow(score_table) * (top/2)) + (top*5)
    y0 <- ((top+1)-g-1) * (top/2) + (top/20)
    y1 <- ((top+1)-g) * (top/2) - (top/20)
    
    indexes <- which(gene_mutation$g == freq_table$gene[g])
    first_i <- indexes[1]
    last_i <- indexes[length(indexes)]
    
    temp <- gene_mutation[(first_i:last_i), ]
    mut_count <- data.frame(table(temp["m"]))
    
    for(i in 1:nrow(mut_count)) 
    {
      if(mut_count$m[i] == "Multi_Hit")
      {
        x1 <- x0 + mut_count$Freq[i] * (top/2)
        rect(xleft = x0, xright = x1, ybottom = y0, ytop = y1, col = "black", border = NA)
        x0 <- x1
      } else
      {
        color <- mutation_color$color[which(mutation_color$mutation == mut_count$m[i])]
        x1 <- x0 + mut_count$Freq[i] * (top/2)
        rect(xleft = x0, xright = x1, ybottom = y0, ytop = y1, col = color, border = NA)
        x0 <- x1
      }
    }
  }
}





# a bar plot to show the number of each type of mutation in a sample
top_plot <- function(maf_file, score_table, top, tmb, mutation_color)
{
  x0 <- -top
  y0 <- (top*(top/2)) + (top/2)
  x1 <- x0
  y1 <- y0 + (tmb * (top/10))
  
  segments(x0, y0, x1, y1, lwd = 2)
  segments(x0, y0, x0-(top/2), y0, lwd = 2)
  segments(x1, y1, x1-(top/2), y1, lwd = 2)
  
  text(x = x0-top, y = y1-((y1-y0)/2), "TMB", srt = 90, font = 2, cex = 0.8)
  text(x = x0-(2*top), y = y0, "0", font = 2, cex = 0.8)
  text(x = x1-(2*top), y = y1, tmb, font = 2, cex = 0.8)
  
  mf <- maf_file[order(maf_file$Tumor_Sample_Barcode), ]
  rownames(mf) <- 1:nrow(mf)
  
  for(s in 1:nrow(score_table))
  {
    x0 <- ((s-1)*(top/2)) + (top/20)
    x1 <- (s*(top/2)) - (top/20)
    y0 <- (top*(top/2)) + (top/2)
    
    indexes <- which(mf$Tumor_Sample_Barcode == score_table$sample[s])
    first_i <- indexes[1]
    last_i <- indexes[length(indexes)]
    
    temp <- mf[(first_i:last_i), ]
    mut_count <- data.frame(table(temp["Variant_Classification"]))
    
    for(i in 1:nrow(mut_count))
    {
      color <- mutation_color$color[which(mutation_color$mutation == mut_count$Variant_Classification[i])]
      y1 <- y0 + (mut_count$Freq[i] * (top/10))
      rect(xleft = x0, xright = x1, ybottom = y0, ytop = y1, col = color, border = NA)
      y0 <- y1
    }
  }
}





# transition and transversion plot
bottom_plot <- function(maf_file, score_table, tmb, top, show_sample_names, snp_color)
{
  mf <- maf_file[order(maf_file$Tumor_Sample_Barcode), ]
  rownames(mf) <- 1:nrow(mf)
  
  for(s in 1:nrow(score_table))
  {
    x0 <- ((s-1)*(top/2)) + (top/20)
    if(show_sample_names == TRUE) y0 <- -(6*top) else y0 <- -top
    x1 <- (s*(top/2)) - (top/20)
    
    indexes <- which(mf$Tumor_Sample_Barcode == score_table$sample[s])
    first_i <- indexes[1]
    last_i <- indexes[length(indexes)]
    
    temp <- mf[(first_i:last_i), ]
    non_snp <- which(temp$Variant_Type != "SNP")
    if(length(non_snp) != 0) temp <- temp[-non_snp, ]
    
    if(nrow(temp) != 0)
    {
      for(e in 1:nrow(temp))
      {
        snp <- paste(temp$Tumor_Seq_Allele1[e], temp$Tumor_Seq_Allele2[e], sep = ">")
        color <- snp_color$color[which(snp_color$snp == snp)]
        temp$color[e] <- color
      }
      
      mut_count <- data.frame(table(temp["color"]))
      
      for(e in 1:length(mut_count$color))
      {
        n <- snp_color$n[which(snp_color$color == mut_count$color[e])]
        mut_count$n[e] <- n[length(n)]
      }
      
      mut_count <- mut_count[order(mut_count$n), ]
      
      for(i in 1:nrow(mut_count))
      {
        color <- snp_color$color[which(snp_color$color == mut_count$color[i])]
        percent <- (mut_count$Freq[i] / sum(mut_count$Freq)) * tmb
        y1 <- y0 - (percent * (top/10))
        rect(xleft = x0, xright = x1, ybottom = y0, ytop = y1, col = color, border = NA)
        y0 <- y1
      }
    } else
    {
      y1 <- y0 - (tmb * (top/10))
      rect(xleft = x0, xright = x1, ybottom = y0, ytop = y1, col = "gray", border = NA)
      y0 <- y1
    }
  }
}





# legends for the main plot and the bottom plot
plot_legend <- function(maf_file, score_table, top, tmb, show_sample_names, mutation_color, snp_color)
{
  snp_color <- snp_color[-seq(2, 12, 2), ]
  
  xl <- (nrow(score_table) * (top/2)) + (top*5)
  xr <- xl + (top/2)
  if(show_sample_names == TRUE) yt <- -(6*top) else yt <- -top
  yb <- yt - (top/2)
  xtext <- xr + top
  
  for(m in 1:3)
  {
    ytext <- yt - (top/4)
    
    col <- snp_color$color[m]
    ann <- snp_color$snp[m]
    
    rect(xleft = xl, xright = xr, ybottom = yb, ytop = yt, col = col, border = NA)
    text(x = xtext, y = ytext, ann, font = 2, cex = 0.5)
    
    yt <- yb - (top/2)
    yb <- yt - (top/2)
  }
  
  xl <- (nrow(score_table) * (top/2)) + (2*(top*5))
  xr <- xl + (top/2)
  if(show_sample_names == TRUE) yt <- -(6*top) else yt <- -top
  yb <- yt - (top/2)
  xtext <- xr + top
  
  for(m in 4:6)
  {
    ytext <- yt - (top/4)
    
    col <- snp_color$color[m]
    ann <- snp_color$snp[m]
    
    rect(xleft = xl, xright = xr, ybottom = yb, ytop = yt, col = col, border = NA)
    text(x = xtext, y = ytext, ann, font = 2, cex = 0.5)
    
    yt <- yb - (top/2)
    yb <- yt - (top/2)
  }
  
  if(show_sample_names == TRUE) y0 <- -(6*top) else y0 <- -top
  
  yt <- y0 - (tmb * (top/10)) - top
  yb <- yt - (top/2)
  xl <- 0
  xr <- xl + (top/2)
  ytext <- yt - (top/4)
  
  maf_mut <- unique(maf_file$Variant_Classification)
  
  for(m in 1:nrow(mutation_color))
  {
    if(mutation_color$mutation[m] %in% maf_mut)
    {
      xtext <- xr + (4*top)
      
      col <- mutation_color$color[m]
      ann <- mutation_color$mutation[m]
      rect(xleft = xl, xright = xr, ybottom = yb, ytop = yt, col = col, border = NA)
      text(x = xtext, y = ytext, ann, font = 2, cex = 0.5)
      
      xl <- xl + (12*top)
      xr <- xr + (12*top)
    }
  }
  
  rect(xleft = xl, xright = xr, ybottom = yb, ytop = yt, col = "black", border = NA)
  text(x = xr + (4*top), y = ytext, "Multi_Hit", font = 2, cex = 0.5)
}
