\name{SNPindex}
\alias{SNPindex}
\title{
SNP-index Calculation
}

\description{
Computes SNP-index values from allele depth (AD) fields of the VCF file,
performs statistical comparison between experimental conditions,
and identifies significantly differentiated SNPs following the
SNP-index framework described by Abe et al. (2012).
The function supports beta-binomial regression and Fisher's exact test,
with automatic test selection based on replicate availability.
}

\usage{
SNPindex(
  vcf_file,
  metadata_file,
  min_depth = 10,
  test_method = c("auto", "beta_binomial", "fisher_exact"),
  PVALUE = 0.05,
  Pvalue_filter = c("all", "any")
)
}

\arguments{

  \item{vcf_file}{
Path to the input VCF file.
The VCF file must contain allele depth (AD) values in the genotype (FORMAT) field.
}

  \item{metadata_file}{
Path to a metadata file describing sample information.
The file must be tab- or whitespace-separated with a header row.

\strong{Required columns:}

\itemize{
  \item \code{sample} – Sample names exactly matching the genotype column names of the VCF file (case-sensitive).
  \item \code{condition} – Experimental group label (e.g., control, treatment).
}

\strong{Optional columns:}

Any additional columns (e.g., \code{tissue}, \code{batch}, \code{replicate})
are automatically treated as grouping variables for stratified analysis.

\strong{Important notes:}

\itemize{
  \item Sample names must match VCF file sample names exactly.
  \item At least two unique \code{condition} values are required.
  \item Mismatched samples will be removed during merging.
}

\strong{Example without grouping variables:}

\tabular{ll}{
sample \tab condition \cr
S1     \tab control \cr
S2     \tab control \cr
S3     \tab treatment \cr
S4     \tab treatment
}

\strong{Example with grouping variables:}

\tabular{llll}{
sample  \tab condition \tab tissue \tab batch \cr
S1      \tab control   \tab leaf   \tab 1 \cr
S2      \tab control   \tab root   \tab 1 \cr
S3      \tab treatment \tab leaf   \tab 1 \cr
S4      \tab treatment \tab root   \tab 2
}
}

  \item{min_depth}{
Minimum total read depth (REF + ALT) required for a SNP to be retained.
Default: \code{10}.
}

  \item{test_method}{
Statistical method used to compare allele frequencies between conditions.

\describe{
  \item{"auto"}{Automatically selects beta-binomial if \eqn{\ge}2 replicates per condition are detected; otherwise Fisher's exact test is used.}
  \item{"beta_binomial"}{Forces beta-binomial regression using \code{VGAM::vglm()}.}
  \item{"fisher_exact"}{Forces Fisher's exact test using \code{stats::fisher.test()}.}
}
}

  \item{PVALUE}{
Significance threshold for identifying significant SNPs.
Default: \code{0.05}.
Filtering is based on raw p-values.
}

  \item{Pvalue_filter}{
Filtering behavior when grouping variables are present.

\describe{
  \item{"all"}{SNP must be significant in all groups.}
  \item{"any"}{SNP is significant if significant in at least one group.}
}
}
}

\details{

The SNP-index is calculated as:

\deqn{SNPindex = ALT / (REF + ALT)}

SNPs with total depth below \code{min_depth} are removed before testing.

\strong{Statistical testing strategy:}

\itemize{
  \item If \eqn{\ge}2 biological replicates are detected per condition,
        beta-binomial regression is applied.
  \item If replicates are insufficient, Fisher's exact test is used.
  \item In \code{"auto"} mode, the test is selected automatically.
}

P-values are adjusted for multiple testing using the
Benjamini–Hochberg (BH) method and reported as FDR.
}

\value{
Returns a list containing:

\describe{
  \item{all_SNPs}{
Data frame of all analyzed SNPs including allele counts,
SNP-index values, p-values, and FDR.
}
  \item{significant_SNPs}{
Subset of SNPs passing the \code{PVALUE} threshold.
}
  \item{summary}{
Summary statistics including total SNPs,
number of significant SNPs, test used, depth threshold, and PVALUE.
}
}
}

\references{
Abe, A., Kosugi, S., Yoshida, K., Natsume, S., Takagi, H.,
Kanzaki, H., Matsumura, H., Yoshida, K., Mitsuoka, C.,
Tamiru, M., Innan, H., Cano, L. M., Kamoun, S., &
Terauchi, R. (2012).
Genome sequencing reveals agronomically important loci in rice
using MutMap.
Nature Biotechnology, 30(2), 174–178.
doi:10.1038/nbt.2095

Benjamini, Y., and Hochberg, Y. (1995).
Controlling the false discovery rate.
Journal of the Royal Statistical Society: Series B, 57(1), 289–300.
}

\seealso{
\code{\link[vcfR]{read.vcfR}},
\code{\link[VGAM]{vglm}},
\code{\link[stats]{fisher.test}}
}

\examples{

vcf_path <- system.file("extdata", "combined_top10_new_smut.vcf",
                        package = "DESNP")

meta_path <- system.file("extdata", "metadata.tsv",
                         package = "DESNP")


result_snpindex <- SNPindex(
  vcf_file = vcf_path,
  metadata_file = meta_path,
  min_depth = 10,
  test_method = "auto",
  PVALUE = 0,
  Pvalue_filter = "any"
)


head(result_snpindex$all_SNPs)
head(result_snpindex$significant_SNPs)
result_snpindex$summary

}

\author{
Sayanti Guha Majumdar, Saima Bano, Nandita Banerjee, Rahul Kumar Tiwari, Dipro Sinha, Subham Ghosh, Sanjeev Kumar
}
