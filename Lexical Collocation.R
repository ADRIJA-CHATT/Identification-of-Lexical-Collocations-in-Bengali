# Load necessary libraries
library(readr); library(dplyr); library(stringr); library(tidytext);
library(tm); library(tidyverse); library(quanteda);

# Read the text data from a compressed file
corpus <- read_lines("C:/Users/ADRIJA/OneDrive/Documents/modified corpus.txt")

# Convert the text data into a tibble for easier manipulation, and use the first 1000 rows
corpus_df <- tibble(text = corpus)

# Extract individual words from the text data and remove any NA values
word_list <- str_extract_all(corpus_df$text, boundary("word")) %>% lapply(na.omit)

# Convert the list of words into a tibble and remove remaining NAs
word_list_df <- tibble(word = unlist(word_list)) %>% na.omit()

# Count word frequencies and sort them in descending order
word_freq_df <- word_list_df %>% count(word, sort = TRUE)

# Generate bigrams (two-word combinations) from the text data
bigram_df <- corpus_df %>% 
  unnest_tokens(bigram, text, token = "ngrams", n = 2) %>% 
  na.omit()

# Count bigram frequencies and split them into two separate columns for the words
bigram_freq_df <- bigram_df %>% 
  count(bigram, sort = TRUE) %>% 
  separate(bigram, into = c("word1", "word2"), sep = " ")

# Filter bigrams with frequency greater than 2
bigram_freq_df <- bigram_freq_df %>% filter(n > 2)

# Calculate total bigram frequency for normalization
N <- sum(bigram_freq_df$n)

# Compute individual word frequencies for each bigram component
for (unit in 1:nrow(bigram_freq_df)) {
  w1 <- bigram_freq_df$word1[unit]
  w2 <- bigram_freq_df$word2[unit]
  w1_freq <- word_freq_df$n[word_freq_df$word == w1]
  w2_freq <- word_freq_df$n[word_freq_df$word == w2]
  if(length(w1_freq)==0)
    w1_freq = 0
  if(length(w2_freq)==0)
    w2_freq = 0
  bigram_freq_df$word1_freq[unit] <- w1_freq
  bigram_freq_df$word2_freq[unit] <- w2_freq
}

# Calculate PMI (Pointwise Mutual Information) for each bigram
for (unit in 1:nrow(bigram_freq_df)) {
  w1w2_freq <- bigram_freq_df$n[unit]
  pmi <- log(w1w2_freq * N / (bigram_freq_df$word1_freq[unit] * bigram_freq_df$word2_freq[unit]))
  bigram_freq_df$PMI_score[unit] <- pmi
}

# Calculate squared LLR (Log Likelihood Ratio), Chi Square, Z-Score and Unigram Subtuple for each bigram
for(unit in 1:nrow(bigram_freq_df)){
  w1_freq <- bigram_freq_df$word1_freq[unit]
  w2_freq <- bigram_freq_df$word2_freq[unit] 
  w1w2_freq <- bigram_freq_df$n[unit]
  contingency <- c(w1w2_freq,w1_freq-w1w2_freq,w2_freq-w1w2_freq,N-w1_freq-w2_freq+w1w2_freq)
  expected <- c(
    sum(contingency[c(1, 2)]) * sum(contingency[c(1, 3)]) / N,
    sum(contingency[c(1, 2)]) * sum(contingency[c(2, 4)]) / N,
    sum(contingency[c(3, 4)]) * sum(contingency[c(1, 3)]) / N,
    sum(contingency[c(3, 4)]) * sum(contingency[c(2, 4)]) / N
  )
  bigram_freq_df$S_LLR[unit] <- -2*sum(log(contingency^2/expected))
  if(is.na(bigram_freq_df$S_LLR[unit])) 
    bigram_freq_df$S_LLR[unit]=0
  bigram_freq_df$UniSub[unit] <- 
    log((contingency[1]*contingency[4])/(contingency[2]*contingency[3]))-3.29*(sum(1/contingency))^(1/2)
  bigram_freq_df$Chisq[unit] <- sum((contingency-expected)^2/expected)
  if(is.na(bigram_freq_df$Chisq[unit])) 
    bigram_freq_df$Chisq[unit]=0
  bigram_freq_df$Z_score[unit] <- (contingency[1]-expected[1])/(expected[1]*(1-(expected[1])/N))^(1/2)
}

# Combine relevant scores into a single data frame and rename columns for clarity
associations <- bigram_freq_df %>%
  select(word1, word2, n, word1_freq, word2_freq, PMI_score,S_LLR, UniSub, Chisq, Z_score) %>%
  rename(w1 = word1, w2 = word2, f_w1w2 = n, f_w1 = word1_freq, f_w2 = word2_freq, Chi_Score = Chisq )
associations <- associations%>%na.omit

standardize = function(x){
  (x-min(x))/(max(x)-min(x))
}
associations$PMI_score <- standardize(associations$PMI_score)
associations$S_LLR <- standardize(associations$S_LLR)
associations$UniSub <- standardize(associations$UniSub)
associations$Chi_Score <- standardize(associations$Chi_Score)
associations$Z_score <- standardize(associations$Z_score)

write.csv(associations,file="Associations.csv",fileEncoding = "utf8")

a1 = associations%>%arrange(desc(Chi_Score))
a2 = associations%>%arrange(desc(Z_score))
f=0
for(unit in 1:nrow(associations)){
  if(a1$w1[unit]!=a2$w1[unit] || a1$w2[unit]!=a2$w2[unit])
  {
    print(unit)
    f=f+1
    if(f==100)
    break}
}

chinz <- associations%>%arrange(desc(Chi_Score))%>%select(w1,w2,f_w1w2,f_w1,f_w2,Chi_Score,Z_score)
for(i in 2:nrow(chinz)){
  chinz$chi_diff[i-1] <- chinz$Chi_Score[i-1]-chinz$Chi_Score[i]
  chinz$z_diff[i-1] <- chinz$Z_score[i-1]-chinz$Z_score[i]
}
chinz$chi_diff[nrow(chinz)]<- 0
chinz$z_diff[nrow(chinz)]<- 0
plot(x=1:nrow(chinz),y=chinz$chi_diff,type="l",col="green",xlab="Bigram No.",ylab="Differences")
lines(x=1:nrow(chinz),y=chinz$z_diff,col="red")
legend(60000,0.05,legend=c("Chi Square","Z Score"),fill=c("green","red"))

plot(x=1:nrow(chinz),y=chinz$Chi_Score,type="l",col="green",xlab="Bigram No.",ylab="Measures")
lines(x=1:nrow(chinz),y=chinz$Z_score,col="red")
legend(600,0.8,legend=c("Chi Square","Z Score"),fill=c("green","red"))
plot(x=1:1000,y=chinz$Chi_Score[1:1000],type="l",col="green",xlab="Bigram No.",ylab="Measures")
lines(x=1:1000,y=chinz$Z_score[1:1000],col="red")

count=0
for(unit in 1:nrow(associations)){
  if(a1$w1[unit]!=a2$w1[unit] || a1$w2[unit]!=a2$w2[unit])
  {
    count=count+1
  }
}