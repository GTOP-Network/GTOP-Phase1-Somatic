# Restore full tissue names in rendered labels. Keep the legacy function name
# so existing plotting scripts need no edits.
tissue_abbreviate <- function(label) {
  if (!is.character(label)) return(label)
  ref <- read.csv(file.path(PACKAGE,'input','shared','tissue_abbreviations_reference.csv'),
                  stringsAsFactors=FALSE)
  pooled <- read.csv(file.path(PACKAGE,'input','shared','tissue_abbreviations.csv'),
                     stringsAsFactors=FALSE)
  dictionary <- rbind(pooled, ref)
  dictionary <- dictionary[!duplicated(dictionary$abbreviation), , drop=FALSE]
  dictionary <- dictionary[order(nchar(dictionary$abbreviation), decreasing=TRUE), ]
  for (i in seq_len(nrow(dictionary))) {
    pattern <- paste0('\\b', dictionary$abbreviation[i], '\\b')
    label <- gsub(pattern, dictionary$tissue[i], label, perl=TRUE)
  }
  # Convert canonical data labels such as Adrenal_Gland to display names.
  dictionary <- rbind(ref, pooled)
  dictionary <- dictionary[order(nchar(dictionary$tissue), decreasing=TRUE), ]
  for (i in seq_len(nrow(dictionary))) {
    pattern <- paste0('\\b', gsub(' ', '[ _]', dictionary$tissue[i], fixed=TRUE), '\\b')
    label <- gsub(pattern, dictionary$tissue[i], label, ignore.case=TRUE, perl=TRUE)
  }
  label
}
ns <- asNamespace('grid')
if (!exists('.tissue_original_textGrob', envir=.GlobalEnv, inherits=FALSE)) {
  .tissue_original_textGrob <- get('textGrob',envir=ns)
  replacement <- function(label, ...) .tissue_original_textGrob(tissue_abbreviate(label), ...)
  unlockBinding('textGrob',ns)
  assign('textGrob',replacement,envir=ns)
  lockBinding('textGrob',ns)
}
