args <- commandArgs(trailingOnly=TRUE)
infile <- if (length(args)>=1) args[1] else "rmsk.txt"
outfile <- if (length(args)>=2) args[2] else "mouse_TE_byFamily.gmt"

rmsk <- read.delim(infile, header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# UCSC rmsk columns (1-based):
# 11:repName 12:repClass 13:repFamily
df <- data.frame(
  repName   = rmsk[[11]],
  repClass  = rmsk[[12]],
  repFamily = rmsk[[13]],
  stringsAsFactors = FALSE
)

# Optional: drop non-TE-ish annotation classes
drop_classes <- c("Simple_repeat","Low_complexity","Satellite","tRNA","rRNA","scRNA","snRNA","srpRNA","Unknown")
df <- df[!(df$repClass %in% drop_classes), ]

sets <- split(df$repName, df$repFamily)
sets <- lapply(sets, function(x) sort(unique(x)))

con <- file(outfile, open="wt")
for (fam in names(sets)) {
  members <- sets[[fam]]
  if (length(members) < 10) next  # optional: skip tiny sets
  writeLines(
    paste(c(paste0("TE_FAM_", fam),
            paste0("RepeatMasker repFamily=", fam),
            members),
          collapse = "\t"),
    con
  )
}
close(con)

message("Wrote: ", outfile)
