\name{submax-package}
\alias{submax-package}
\docType{package}
\title{
\packageTitle{submax}
}
\description{
\packageDescription{submax}
}
\details{

The DESCRIPTION file:
\packageDESCRIPTION{submax}
\packageIndices{submax}
The main function is submax().  Also helpful is score().  See their documentation.
}
\author{
\packageAuthor{submax}

Maintainer: \packageMaintainer{submax}
}
\references{
Lee, K., Small, D. S., & Rosenbaum, P. R. (2018) <doi:10.1111/biom.12884> A powerful approach to the study of moderate effect modification in observational studies. Biometrics, 74(4), 1161-1170.
}

\keyword{ package }

\examples{
#Reproduces parts of Table 2 of Lee et al. (2018)
data(Active)
submax(Active$delta,Active[,1:7],gamma=1.70,alternative="less")
}
