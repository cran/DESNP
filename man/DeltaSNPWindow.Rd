\name{DeltaSNPWindow}
\alias{DeltaSNPWindow}
\title{
Sliding Window Analysis of \eqn{\Delta}SNP-index
}

\description{
DeltaSNPWindow compute \eqn{\Delta}SNP-index values across chromosomes using an
overlapping sliding-window approach to identify genomic regions exhibiting
allele frequency differentiation between experimental conditions. The method
follows the QTL-seq framework described by Takagi et al. (2013), which builds
upon the SNP-index strategy introduced by Abe et al. (2012). The function
computes the mean \eqn{\Delta}SNP-index within each window to highlight consistent allele
frequency differences and optionally applies a Wilcoxon signed-rank test to
evaluate whether window-level deviations significantly differ from zero.
Multiple testing correction is performed using the Benjamini–Hochberg method.
Regions showing strong and statistically supported \eqn{\Delta}SNP-index signals represent
candidate loci enriched for biologically relevant allele frequency shifts.
}

\usage{
DeltaSNPWindow(
  deltasnp_input,
  delta_cols = NULL,
  window_size = 1e6,
  step_size = 1e5,
  run_wilcoxon = TRUE
)
}

\arguments{

  \item{deltasnp_input}{
  A file path (TSV format) or a data frame containing SNP data.
  The input must contain at least the following columns:
  \code{CHROM} (chromosome name) and \code{POS} (genomic position).
  }

  \item{delta_cols}{
  Character vector or numeric indices specifying \eqn{\Delta}SNP-index columns.
  If \code{NULL}, columns containing both "delta" and "snp"
  (case-insensitive) and numeric values are automatically detected.
  }

  \item{window_size}{
  Size of sliding windows in base pairs.
  Default is \code{1e6} (1 Mb).
  }

  \item{step_size}{
  Step size for sliding windows in base pairs.
  Default is \code{1e5} (100 kb).
  }

  \item{run_wilcoxon}{
  Logical value indicating whether to perform Wilcoxon signed-rank
  test for each window. If \code{TRUE}, p-values and FDR-adjusted
  p-values (Benjamini-Hochberg method) are computed.
  }
}

\details{

The function:

\itemize{
  \item Generates sliding windows for each chromosome.
  \item Calculates mean \eqn{\Delta}SNP-index within each window.
  \item Optionally performs Wilcoxon signed-rank test
        to test deviation from zero.
  \item Adjusts p-values using Benjamini-Hochberg FDR correction.
}

}

\value{

A data frame containing:

\itemize{
  \item \code{seqnames} – Chromosome name
  \item \code{start} – Window start position
  \item \code{end} – Window end position
  \item \code{width} – Window width
  \item \code{strand} – Genomic strand
  \item Mean \eqn{\Delta}SNP-index columns (prefixed with \code{mean_})
  \item Wilcoxon p-values (if enabled)
  \item FDR-adjusted p-values (if enabled)
}

}

\references{

Abe, A., Kosugi, S., Yoshida, K., Natsume, S., Takagi, H.,
Kanzaki, H., Matsumura, H., Yoshida, K., Mitsuoka, C.,
Tamiru, M., Innan, H., Cano, L. M., Kamoun, S., Terauchi, R. (2012).
Genome sequencing reveals agronomically important loci in rice
using MutMap.
Nature Biotechnology, 30(2), 174–178.
doi:10.1038/nbt.2095

Takagi, H., Abe, A., Yoshida, K., Kosugi, S., Natsume, S.,
Mitsui, H., Uemura, A., Utsushi, H., Tamiru, M.,
Takahashi, R., Goto, K., Terauchi, R. (2013).
QTL-seq: rapid mapping of quantitative trait loci in rice
by whole genome resequencing of DNA from two bulked populations.
Plant Journal, 74(1), 174–183.
doi:10.1111/tpj.12105

Benjamini, Y., and Hochberg, Y. (1995).
Controlling the false discovery rate: a practical and powerful
approach to multiple testing.
Journal of the Royal Statistical Society: Series B, 57(1), 289–300.

}

\examples{

example_file <- system.file(
  "extdata",
  "All_delta_SNPs_Index.tsv",
  package = "DESNP"
)

window_result <- DeltaSNPWindow(
  deltasnp_input = example_file,
  window_size = 5e5,
  step_size = 1e5,
  run_wilcoxon = TRUE
)

head(window_result)

}

\author{
Sayanti Guha Majumdar, Saima Bano, Nandita Banerjee, Rahul Kumar Tiwari, Dipro Sinha, Subham Ghosh, Sanjeev Kumar
}
