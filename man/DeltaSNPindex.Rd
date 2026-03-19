\name{DeltaSNPindex}
\alias{DeltaSNPindex}
\title{
Compute Delta SNP-index
}

\description{
DeltaSNPindex calculates the difference in SNP-index values between two experimental conditions
using output from the \code{SNPindex()} function. The Delta SNP-index (\eqn{\Delta}SNP-index) is computed
as the subtraction of SNP-index values between groups for each SNP position, representing allele
frequency changes between conditions. This approach is based on the QTL-seq strategy described by Takagi et al. (2013).
The function also supports automatic group detection and optional threshold-based filtering to
identify SNPs showing substantial allele frequency differentiation.
}

\usage{
DeltaSNPindex(
  snpindex_input,
  meta_file = NULL,
  filter_deltaSNP = TRUE,
  deltaSNP_threshold = 0.5,
  filter_direction  = c("both", "greater", "lesser"),
  column_filter     = c("all", "any")
)
}

\arguments{

  \item{snpindex_input}{
Either:

\itemize{
  \item Path to a tab-delimited SNP-index file (e.g., output of \code{SNPindex()}), or
  \item A data frame containing SNP-index columns.
}

The input must contain columns beginning with \code{SNPindex_}.
}

  \item{meta_file}{
Optional path to a metadata file describing condition groupings.

The file must contain columns:
\itemize{
  \item \code{column} – SNP-index column name
  \item \code{condition} – condition label
}

Optional:
\itemize{
  \item \code{group} – allows multiple independent group comparisons
}

If \code{NULL}, automatic control detection mode is used.
}

  \item{filter_deltaSNP}{
Logical; whether to apply threshold-based filtering.
Default: \code{TRUE}.
}

  \item{deltaSNP_threshold}{
Numeric threshold for filtering \eqn{\Delta}SNP-index values.
Default: \code{0.5}.
}

  \item{filter_direction}{
Filtering direction:

\describe{
  \item{"both"}{Select SNPs with |\eqn{\Delta}SNP-index| \eqn{\ge} threshold}
  \item{"greater"}{Select SNPs with \eqn{\Delta}SNP-index \eqn{\ge} threshold}
  \item{"lesser"}{Select SNPs with \eqn{\Delta}SNP-index \eqn{\le} -threshold}
}
}

  \item{column_filter}{
Determines filtering behavior when multiple delta SNP-index columns exist:

\describe{
  \item{"any"}{SNP passes if any delta SNP-index column satisfies threshold}
  \item{"all"}{SNP passes only if all delta SNP-index columns satisfy threshold}
}
}

}

\details{

\eqn{\Delta}SNP-index is calculated as:

\deqn{\Delta SNPindex = SNPindex_{condition2} - SNPindex_{condition1}}

Modes of operation:

\strong{1. Metadata mode}

If \code{meta_file} is provided:
\itemize{
  \item If a group has exactly 2 conditions → single \eqn{\Delta}SNP-index column
  \item If more than 2 conditions → all pairwise comparisons are generated
}

\strong{2. Auto mode}

If \code{meta_file = NULL}, the function:
\itemize{
  \item Automatically detects control columns (control/ctrl/c)
  \item Computes treatment vs control \eqn{\Delta}SNP-index
  \item Falls back to pairwise comparisons if no control is detected
}

The function returns all computed \eqn{\Delta}SNP-index values and optionally filtered results.
}

\value{

Returns a list containing:

\describe{
  \item{all_delta_SNPs}{Data frame containing all computed \eqn{\Delta}SNP-index values}
  \item{filtered_delta_SNPs}{Filtered SNPs based on threshold}
  \item{summary}{Summary statistics of the analysis}
}

}

\references{

Takagi, H., Abe, A., Yoshida, K., Kosugi, S., Natsume, S.,
Mitsui, H., Uemura, A., Utsushi, H., Tamiru, M.,
Takahashi, R., Goto, K., Terauchi, R. (2013).
QTL-seq: rapid mapping of quantitative trait loci in rice
by whole genome resequencing of DNA from two bulked populations.
Plant Journal, 74(1), 174–183.
doi:10.1111/tpj.12105

}

\examples{

snp_file <- system.file("extdata", "All_SNPs_Index.tsv",
                        package = "DESNP")

meta_file <- system.file("extdata", "meta_columns.tsv",
                         package = "DESNP")

result_deltasnpindex <- DeltaSNPindex(
  snpindex_input = snp_file,
  meta_file = meta_file,
  deltaSNP_threshold = 0,
  filter_direction = "both",
  column_filter = "any"
)

head(result_deltasnpindex$all_delta_SNPs)
head(result_deltasnpindex$filtered_delta_SNPs)
result_deltasnpindex$summary

}

\author{
Sayanti Guha Majumdar, Saima Bano, Nandita Banerjee, Rahul Kumar Tiwari, Dipro Sinha, Subham Ghosh, Sanjeev Kumar
}
