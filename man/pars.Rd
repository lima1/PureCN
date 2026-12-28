\name{pars}
\alias{pars}
\docType{data}
\title{
A list of GRanges containing pseudoautosomal region positions.
}
\description{
A list of \code{GRanges} objects with the positions of the pseudoautosomal
regions PAR1 and PAR2 on chrX and chrY for hg19 and hg38. Used by
\code{\link{runAbsoluteCN}} to treat these regions as diploid in male
samples.
}
\usage{data(pars)}
\value{
    A list with two \code{GRanges} objects, "hg19" and "hg38", each with
four ranges: PAR1 and PAR2 on chrX, followed by PAR1 and PAR2 on chrY.
}
\references{
Coordinates of the Genome Reference Consortium, as listed by Ensembl and
the UCSC genome browser.
}
\examples{
data(pars)
}
\keyword{datasets}
