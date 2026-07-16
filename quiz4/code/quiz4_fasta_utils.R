# func1: reading FASTA files
func1_read_fasta <- function(file) {
  fasta.lines <- readLines(file)
  fasta.header <- fasta.lines[stringr::str_starts(fasta.lines, ">")][1]

  if (is.na(fasta.header)) {
    stop(stringr::str_c("No FASTA header was found in: ", file))
  }

  fasta.name <- fasta.header %>%
    stringr::str_remove("^>") %>%
    stringr::word(1)

  fasta.sequence <- fasta.lines[
    !stringr::str_starts(fasta.lines, ">") & fasta.lines != ""
  ] %>%
    stringr::str_c(collapse = "") %>%
    stringr::str_to_upper()

  list(
    name = fasta.name,
    sequence = fasta.sequence
  )
}

# func2: writing FASTA files
func2_write_fasta <- function(file, name, sequence, line_width = 60) {
  sequence.length <- nchar(sequence)
  sequence.starts <- seq(1, sequence.length, by = line_width)

  sequence.lines <- stringr::str_sub(
    sequence,
    sequence.starts,
    pmin(sequence.starts + line_width - 1, sequence.length)
  )

  writeLines(
    c(stringr::str_c(">", name), sequence.lines),
    file
  )
}
