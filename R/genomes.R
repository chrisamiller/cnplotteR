## Built-in chromosome lengths for common genome builds.
##
## Only autosomes, X and Y are included: alt, random, unplaced and
## mitochondrial contigs are left out because copy-number plots never show
## them. Lengths come from the UCSC <build>.chrom.sizes files (T2T-CHM13
## v2.0 is UCSC "hs1").

GENOME_LENGTHS <- list(
    hg18 = c(
        chr1 = 247249719,
        chr2 = 242951149,
        chr3 = 199501827,
        chr4 = 191273063,
        chr5 = 180857866,
        chr6 = 170899992,
        chr7 = 158821424,
        chr8 = 146274826,
        chr9 = 140273252,
        chr10 = 135374737,
        chr11 = 134452384,
        chr12 = 132349534,
        chr13 = 114142980,
        chr14 = 106368585,
        chr15 = 100338915,
        chr16 = 88827254,
        chr17 = 78774742,
        chr18 = 76117153,
        chr19 = 63811651,
        chr20 = 62435964,
        chr21 = 46944323,
        chr22 = 49691432,
        chrX = 154913754,
        chrY = 57772954
    ),
    hg19 = c(
        chr1 = 249250621,
        chr2 = 243199373,
        chr3 = 198022430,
        chr4 = 191154276,
        chr5 = 180915260,
        chr6 = 171115067,
        chr7 = 159138663,
        chr8 = 146364022,
        chr9 = 141213431,
        chr10 = 135534747,
        chr11 = 135006516,
        chr12 = 133851895,
        chr13 = 115169878,
        chr14 = 107349540,
        chr15 = 102531392,
        chr16 = 90354753,
        chr17 = 81195210,
        chr18 = 78077248,
        chr19 = 59128983,
        chr20 = 63025520,
        chr21 = 48129895,
        chr22 = 51304566,
        chrX = 155270560,
        chrY = 59373566
    ),
    hg38 = c(
        chr1 = 248956422,
        chr2 = 242193529,
        chr3 = 198295559,
        chr4 = 190214555,
        chr5 = 181538259,
        chr6 = 170805979,
        chr7 = 159345973,
        chr8 = 145138636,
        chr9 = 138394717,
        chr10 = 133797422,
        chr11 = 135086622,
        chr12 = 133275309,
        chr13 = 114364328,
        chr14 = 107043718,
        chr15 = 101991189,
        chr16 = 90338345,
        chr17 = 83257441,
        chr18 = 80373285,
        chr19 = 58617616,
        chr20 = 64444167,
        chr21 = 46709983,
        chr22 = 50818468,
        chrX = 156040895,
        chrY = 57227415
    ),
    t2t_chm13 = c(
        chr1 = 248387328,
        chr2 = 242696752,
        chr3 = 201105948,
        chr4 = 193574945,
        chr5 = 182045439,
        chr6 = 172126628,
        chr7 = 160567428,
        chr8 = 146259331,
        chr9 = 150617247,
        chr10 = 134758134,
        chr11 = 135127769,
        chr12 = 133324548,
        chr13 = 113566686,
        chr14 = 101161492,
        chr15 = 99753195,
        chr16 = 96330374,
        chr17 = 84276897,
        chr18 = 80542538,
        chr19 = 61707364,
        chr20 = 66210255,
        chr21 = 45090682,
        chr22 = 51324926,
        chrX = 154259566,
        chrY = 62460029
    ),
    mm9 = c(
        chr1 = 197195432,
        chr2 = 181748087,
        chr3 = 159599783,
        chr4 = 155630120,
        chr5 = 152537259,
        chr6 = 149517037,
        chr7 = 152524553,
        chr8 = 131738871,
        chr9 = 124076172,
        chr10 = 129993255,
        chr11 = 121843856,
        chr12 = 121257530,
        chr13 = 120284312,
        chr14 = 125194864,
        chr15 = 103494974,
        chr16 = 98319150,
        chr17 = 95272651,
        chr18 = 90772031,
        chr19 = 61342430,
        chrX = 166650296,
        chrY = 15902555
    ),
    mm10 = c(
        chr1 = 195471971,
        chr2 = 182113224,
        chr3 = 160039680,
        chr4 = 156508116,
        chr5 = 151834684,
        chr6 = 149736546,
        chr7 = 145441459,
        chr8 = 129401213,
        chr9 = 124595110,
        chr10 = 130694993,
        chr11 = 122082543,
        chr12 = 120129022,
        chr13 = 120421639,
        chr14 = 124902244,
        chr15 = 104043685,
        chr16 = 98207768,
        chr17 = 94987271,
        chr18 = 90702639,
        chr19 = 61431566,
        chrX = 171031299,
        chrY = 91744698
    ),
    mm39 = c(
        chr1 = 195154279,
        chr2 = 181755017,
        chr3 = 159745316,
        chr4 = 156860686,
        chr5 = 151758149,
        chr6 = 149588044,
        chr7 = 144995196,
        chr8 = 130127694,
        chr9 = 124359700,
        chr10 = 130530862,
        chr11 = 121973369,
        chr12 = 120092757,
        chr13 = 120883175,
        chr14 = 125139656,
        chr15 = 104073951,
        chr16 = 98008968,
        chr17 = 95294699,
        chr18 = 90720763,
        chr19 = 61420004,
        chrX = 169476592,
        chrY = 91455967
    )

)

## Accepted names for each build, matched case-insensitively. b37 is GRCh37
## with bare chromosome names (1, 2, ... X, Y); b38 is the Broad GRCh38
## bundle, which keeps the "chr" prefix.
GENOME_ALIASES <- c(
    hg18 = "hg18", ncbi36 = "hg18",
    hg19 = "hg19", grch37 = "hg19", b37 = "b37",
    hg38 = "hg38", grch38 = "hg38", b38 = "hg38",
    "t2t-chm13" = "t2t_chm13", t2t = "t2t_chm13", chm13 = "t2t_chm13",
    hs1 = "t2t_chm13",
    mm9 = "mm9", mm10 = "mm10", grcm38 = "mm10", mm39 = "mm39",
    grcm39 = "mm39"
)

#' Names accepted by get_genome()
list_genomes <- function() {
    return(names(GENOME_ALIASES))
}

#' Built-in chromosome lengths for a genome build
#'
#' @param build a name from list_genomes(), e.g. "hg38", "b37", "mm10".
#' @param sex "female" drops chrY, so that a chrY-free sample isn't shown
#'   with an empty chromosome.
#' @return data.frame with columns chr, length, in karyotype order.
get_genome <- function(build = "hg38", sex = c("male", "female")) {
    sex <- match.arg(sex)
    key <- GENOME_ALIASES[tolower(build)]
    if (is.na(key)) {
        stop("unknown genome '", build, "'; choose one of ",
             paste(list_genomes(), collapse = ", "),
             " or give a .genome file", call. = FALSE)
    }
    lengths <- if (key == "b37") GENOME_LENGTHS$hg19 else GENOME_LENGTHS[[key]]
    genome <- data.frame(chr = names(lengths), length = unname(lengths),
                         stringsAsFactors = FALSE)
    if (key == "b37") {
        genome$chr <- sub("^chr", "", genome$chr)
    }
    if (sex == "female") {
        genome <- genome[!genome$chr %in% c("chrY", "Y"), ]
    }
    rownames(genome) <- NULL
    return(genome)
}

#' Read a .genome file of chromosome lengths
#'
#' Tab-separated chr and length, as used by bedtools; any further columns
#' (such as the ploidy column of old entrypoints files) are ignored.
#' Chromosome order in the file sets plotting order.
read_genome_file <- function(file) {
    genome <- utils::read.table(file, sep = "\t", quote = "",
                                comment.char = "#", stringsAsFactors = FALSE,
                                colClasses = "character", fill = TRUE)
    if (ncol(genome) < 2) {
        stop("genome file needs two columns (chr, length): ", file,
             call. = FALSE)
    }
    genome <- data.frame(chr = genome[[1]],
                         length = suppressWarnings(as.numeric(genome[[2]])),
                         stringsAsFactors = FALSE)
    ## A header row is the only line whose length isn't a number.
    genome <- genome[!is.na(genome$length), ]
    rownames(genome) <- NULL
    return(genome)
}

#' A genome build name or the path to a .genome file
load_genome <- function(genome = "hg38", sex = "male") {
    if (file.exists(genome)) {
        lengths <- read_genome_file(genome)
        if (sex == "female") {
            lengths <- lengths[!lengths$chr %in% c("chrY", "Y"), ]
        }
        return(lengths)
    }
    return(get_genome(genome, sex))
}

#' Standardize a sample sex to "male", "female" or NULL
#'
#' Accepts M, Male, F, Female in any capitalization.
normalize_sample_sex <- function(sample_sex) {
    if (is.null(sample_sex)) {
        return(NULL)
    }
    key <- tolower(trimws(sample_sex))
    sexes <- c(m = "male", male = "male", f = "female", female = "female")
    if (length(key) != 1 || !key %in% names(sexes)) {
        stop("sample sex must be male or female (or M/F), not '",
             paste(sample_sex, collapse = ","), "'", call. = FALSE)
    }
    return(unname(sexes[key]))
}

#' Add the copy number each chromosome is expected to have in a sample
#'
#' @param sample_sex NULL or "female": every chromosome at `ploidy`;
#'   "male": X and Y at `ploidy / 2`.
#' @return `genome` with an `expected` column.
add_expected_cn <- function(genome, sample_sex = NULL, ploidy = 2) {
    genome$expected <- rep(ploidy, nrow(genome))
    if (identical(sample_sex, "male")) {
        is_sex_chrom <- sub("^chr", "", genome$chr) %in% c("X", "Y")
        genome$expected[is_sex_chrom] <- ploidy / 2
    }
    return(genome)
}

#' Expected copy number for each of `chr`, or `baseline` when the genome
#' carries no `expected` column
expected_cn_for <- function(chr, genome, baseline = 2) {
    if (!"expected" %in% names(genome)) {
        return(rep(baseline, length(chr)))
    }
    return(genome$expected[match(chr, genome$chr)])
}

#' Add a cumulative genome offset column, in file order
add_offsets <- function(genome) {
    genome$offset <- c(0, cumsum(genome$length)[-nrow(genome)])
    return(genome)
}
