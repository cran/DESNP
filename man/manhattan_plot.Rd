\name{manhattan_plot}
\alias{manhattan_plot}
\title{
Genome-wide Manhattan Plot for SNP Index and \eqn{\Delta}SNP Index
}

\description{
Generates a customizable genome-wide Manhattan plot for SNP index
(\code{SNPindex_}) or \eqn{\Delta}SNP index (\code{delta_snp_index_}) values. 
The function automatically detects appropriate SNP index columns
or allows the user to specify columns manually. It computes cumulative
genomic positions across chromosomes and produces a \code{ggplot} object.
Faceting is supported when multiple SNP index columns are plotted.
}

\usage{
manhattan_plot(
  input_data,
  plot_cols = NULL,
  plot_title = "Genome-wide Manhattan Plot of SNP Index",
  x_label = "Chromosome",
  y_label = NULL,
  y_limits = c(0, 1),
  y_breaks = NULL,
  x_expand = 0.01,
  point_size = 0.7,
  point_alpha = 0.7,
  hline_value = 0.5,
  hline_linetype = "dashed",
  hline_color = "black",
  title_size = 14,
  title_face = "bold",
  axis_title_size = 12,
  axis_text_size = 8,
  axis_text_angle = 40,
  facet_ncol = 1,
  facet_scales = "free_y"
)
}

\arguments{

\item{input_data}{
Either a path to a tab-delimited SNP result file or a data frame containing SNP data.

The data must contain:
\itemize{
\item \code{CHROM} — Chromosome name
\item \code{POS} — Genomic position
\item One or more SNP index or \eqn{\Delta}SNP index columns
}
Column names are case-insensitive for \code{CHROM} and \code{POS}.
}

\item{plot_cols}{
Optional character vector specifying which columns to plot.

If NULL (default):
\itemize{
\item The function first searches for columns matching
\code{^delta_snp_index(_.*)?$}
\item If none found, searches for \code{^SNPindex_}
\item Delta SNP index columns are prioritized
}
}

\item{plot_title}{Main title of the Manhattan plot.}
\item{x_label}{Label for x-axis.}
\item{y_label}{Label for y-axis. Automatically set to \eqn{\Delta}SNP index for delta columns, or “SNP index” for SNPindex columns if NULL.}
\item{y_limits}{Numeric vector specifying y-axis limits. Default: \code{c(0, 1)}}
\item{y_breaks}{Custom y-axis tick marks. If NULL, ggplot default is used.}
\item{x_expand}{Expansion factor for x-axis spacing.}
\item{point_size}{Size of plotted SNP points.}
\item{point_alpha}{Transparency level of points (0–1).}
\item{hline_value}{Y-value for horizontal reference line. Default: \code{0.5}}
\item{hline_linetype}{Line type for horizontal reference line.}
\item{hline_color}{Color of horizontal reference line.}
\item{title_size}{Font size of plot title.}
\item{title_face}{Font face of title (e.g., "bold").}
\item{axis_title_size}{Font size of axis titles.}
\item{axis_text_size}{Font size of axis tick labels.}
\item{axis_text_angle}{Rotation angle of chromosome labels.}
\item{facet_ncol}{Number of columns when faceting multiple SNP index types.}
\item{facet_scales}{Scaling for faceted plots ("fixed", "free", "free_y").}

}

\details{

\strong{Automatic Column Detection}

If \code{plot_cols = NULL}, the function:

\enumerate{
\item Searches for columns matching \code{^delta_snp_index(_.*)?$}
\item If none found, searches for \code{^SNPindex_}
\item Stops if no matching columns are detected.
}

\strong{Cumulative Genome Position}

To create a genome-wide Manhattan plot across multiple chromosomes:

\itemize{
\item Chromosome lengths are calculated using maximum POS.
\item Cumulative offsets are computed.
\item SNP positions are shifted accordingly.
}

This ensures chromosomes appear sequentially along the x-axis.

\strong{Faceting}

If more than one SNP index column is plotted:

\itemize{
\item Separate panels are created using \code{facet_wrap()}
\item Y-axis scaling can be controlled via \code{facet_scales}
}

\strong{Plot Output}

The function \strong{returns a \code{ggplot} object}. 
Use \code{ggsave()} if you want to save PNG, PDF, or TIFF files manually.
}

\value{
A \code{ggplot} object representing the Manhattan plot.
}

\examples{

example_file <- system.file(
  "extdata",
  "All_delta_SNPs_Index.tsv",
  package = "DESNP"
)

manhattan_plot(input_data = example_file)

# Plot specific column
manhattan_plot(
  input_data = example_file,
  plot_cols = c("delta_snp_index_SNPindex_trt_200dai_vs_SNPindex_control_200dai")
)

# Custom y-limits and horizontal line
manhattan_plot(
  input_data = example_file,
  y_limits = c(-1, 1),
  hline_value = 0
)

}

\author{
Sayanti Guha Majumdar, Saima Bano, Nandita Banerjee, Rahul Kumar Tiwari, Dipro Sinha, Subham Ghosh, Sanjeev Kumar
}
