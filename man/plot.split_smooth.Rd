\name{plot.split_smooth}
\alias{plot.split_smooth}
\title{Plot a split_smooth fit}
\description{Plots the counts divided by exposure and the smoothed intensity.}
\usage{\method{plot}{split_smooth}(x, y = NULL, exposure = 1, ...)}
\arguments{
\item{x}{A \code{"split_smooth"} fit.}
\item{y}{Counts used in the fit. If omitted, only the fitted curve is drawn
  unless the counts can be found from the call.}
\item{exposure}{Exposure used in the fit (default 1).}
\item{...}{Passed to \code{plot}.}
}
