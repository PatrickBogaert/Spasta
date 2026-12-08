<img src="./images/logo&text.png" width=400px>

---

# [&uarr;](./README.md) Spasta.jl - Version history

## 0.4.0 (December 08, 2026)

* `pcaplot()` function added in **src** for principal component analysis
* `crossvalid()`function added in **src** for leave-one-out cross-validation 
   using all implemented prediction methods
* `cdf2pdf()`function added in **src** for converting a cdf to a pdf
* `gausstransform()` function added in **src** for transforming a Gaussian distribution
* `gaussmultprob_MC()` function added in **src** for multivariate Gaussian integration
* `gaussmultcdf_MC()` function deprecated and replaced with `gaussmultprob_MC()`
* `polygonaverage` function added in **src** for predicting polygonal block averages
* `example8.md` added in **examples** for illustrating Gaussian transformations
* reordering of arguments in `gwregression()` for the sake of harmonization
* few minor tweaks and fixes in various examples, functions and docstrings

## 0.3.0 (September 01, 2026)

* `UT_polygon()` function added in **src** for sanitizing the definition of a polygon
* `ispip()` function added in **src** for the points-in-polygon binary test
* `randpolygon()` function added in **src** for random draws over a polygon
* `gridpolygon()` function added in **src** for creating a grid inside a polygon
* `randsobol()` function added in **src** for Sobol quasi-random sequence
* `gaussmultrand()` function deprecated and replaced with `randgaussmult()` (same arguments)
* `randgaussmult()`, `gaussmultcdf_MC()`, `gaussmultmom_MC()` functions can 
   now use both pseudo-random and quasi-random numbers
* few minor tweaks and fixes in various examples, functions and docstrings

## 0.2.1 (August 24, 2026)

* `polygonplot()` function added in **src** for masking areas on a plot
* `pairsplot2D()` function deprecated and replaced with `pairsplot()` (same arguments)
* automatic display disabled for all **PREDICTION** functions; see `content()` for a list
* few minor tweaks and fixes in various examples, functions and docstrings

## 0.2.0 (August 19, 2026)

* `BDF2ME()` and `BDFgauss()` functions added in **src** for Bayesian data fusion (BDF)
* `codeblocks()` function added in **src** for parsing blocks of code inside a file
* `VirginiaWater_Ca.csv` and `VirginiaWater_pH.csv` added in **datasets**
* `example6.md` and `example7.md` added in **examples** for `krigingME()` and BDF
* optional `verb` argument added for all **PREDICTION** functions; see `content()` for a list
* major typos fixed in `example2.md` (possibly prevented other examples to work as expected)
* few minor tweaks and fixes in various functions and docstrings

## 0.1.0 (August 05, 2026)

Initial release of a fully functional and documented version of the unregistered package. Next versions are expected to add additional stochastic prediction methods and space-time analysis tools.
