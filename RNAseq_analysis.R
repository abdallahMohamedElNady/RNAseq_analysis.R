library(Biostrings)
library(pwalign)

OrgSeq = DNAString("ATGCGTACGGT")
MutSeq = DNAString("ATGCCTACGGT")

aligment = pwalign::pairwiseAlignment(OrgSeq, MutSeq, type = "global")
print(aligment)

set.seed(123)

counts <- matrix(sample(0:20, 12 * 4, replace = TRUE), nrow = 12, ncol = 4)

rownames(counts) <- paste0("Gene", 1:12)
colnames(counts) <- c("Control1", "Control2", "Tumor1", "Tumor2")

counts[3,1] <- NA
counts[8,4] <- NA

genes = rowSums(counts, na.rm = TRUE) > 10
FilteredData = counts[genes, ]

print(FilteredData)
print(genes)

impute_val <- apply(FilteredData, 1, function(x) mean(x, na.rm = TRUE))

for(i in 1:nrow(FilteredData)) {
  FilteredData[i, is.na(FilteredData[i, ])] <- impute_val[i]
}

print(FilteredData)

SampleSums = colSums(FilteredData)
CPMData = t(t(FilteredData) / SampleSums) * 1e6

print(SampleSums)
print(CPMData)

LogData = log2(CPMData + 1)

print(LogData)

ScaledData = t(scale(t(LogData)))

print(ScaledData)

par(mfrow = c(1, 2))

boxplot(log2(counts + 1), main = "Raw Data", col = "tomato")
boxplot(ScaledData, main = "Normalized Data", col = "skyblue")

par(mfrow = c(1, 1))