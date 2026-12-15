options(device=function(...) grDevices::pdf(file=tempfile(fileext=".pdf"),...))
.source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
.file_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
.common_file <- if (length(.source_files)) tail(.source_files, 1)[[1]] else sub("^--file=", "", .file_arg[[1]])
.common_file <- normalizePath(.common_file, mustWork=TRUE)

.common_dir <- dirname(.common_file)
.bundle_root <- dirname(dirname(.common_dir))  # shared/ now lives under input/
if (requireNamespace("renv", quietly=TRUE) && dir.exists(file.path(.bundle_root,"renv","library"))) renv::load(.bundle_root, quiet=TRUE)
figure_paths <- function(script_file, figure) {
  section <- dirname(dirname(normalizePath(script_file, mustWork=TRUE)))
  input <- file.path(section, "input", figure)
  output <- file.path(section, "output")
  if (!dir.exists(input)) stop("Missing packaged input directory: ", input)
  dir.create(output, recursive=TRUE, showWarnings=FALSE)
  results <- file.path(.bundle_root, "validation", "generated", figure)
  dir.create(results, recursive=TRUE, showWarnings=FALSE)
  list(input=input, output=output, results=results)
}
# Restore full tissue names in rendered labels. Keep the legacy function name
# so existing plotting scripts need no edits.
tissue_abbreviate <- function(label) {
  if (!is.character(label)) return(label)
  # Full tissue display names are defined here; no external label files are needed.
  ref <- data.frame(tissue=c("Whole blood", "Liver", "Pancreas Head", "Adrenal gland", "Muscle", "Gallbladder", "Skin", "Lung Apex", "Right Atrium", "Lung Base", "Left Ventricle", "Right Ventricle", "Colon", "Esophagus", "Left Atrium", "Stomach", "Tricuspid Valve", "Mitral Valve", "Small Intestine", "Spleen", "Aortic Arch", "Thoracic Aorta", "Ovary", "Uterus", "Adipose", "Pancreas Tail", "Pancreas Body", "Common Iliac Artery", "Trachea", "Diaphragm"),
    abbreviation=c("WHLBLD", "LIVER", "PNCREASH", "ADRNLG", "MUSCLE", "GLBLDER", "SKIN", "LUNGA", "HEARTRA", "LUNGB", "HEARTLV", "HEARTRV", "COLON", "ESP", "HEARTLA", "STMACH", "HEARTTV", "HEARTMV", "SMINT", "SPLEEN", "ARTARCH", "THRAORT", "OVARY", "UTERUS", "ADP", "PNCREAST", "PNCREASB", "ARTCIL", "TRACHEA", "DIAPH"), stringsAsFactors=FALSE)
  pooled <- data.frame(tissue=c("Heart (pooled)", "Pancreas (pooled)", "Muscle", "Liver", "Lung (pooled)", "Skin", "Adrenal gland", "Gallbladder", "Whole blood"),
    abbreviation=c("HEART", "PNCREAS", "MUSCLE", "LIVER", "LUNG", "SKIN", "ADRNLG", "GLBLDER", "WHLBLD"), stringsAsFactors=FALSE)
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

# Accept the legacy model feature name in archived source tables.
region_feature_name <- function(feature) {
  replace(feature, !is.na(feature) & feature == "Unknown", "unlifted")
}
