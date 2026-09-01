<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Documentation

[What is Spasta.jl ?](#what-is-spastajl-)&nbsp;| 
[Getting started](#getting-started)&nbsp;|
[Notational conventions](#notational-conventions)&nbsp;| 
[Package dependencies](#package-dependencies)&nbsp;| 
[Spasta.jl and BMELIB](#spastajl-and-bmelib)&nbsp;| 
[(Co)variogram models](#covariogram-models)&nbsp;| 

## What is Spasta.jl ? 

[&uarr;](#top)
**Spasta.jl** is a set of tools for processing spatial and space-time data by covering exploratory data analysis, modeling, prediction, and simulation. Out of the box, it:
* natively handles spatial and space-time data with elaborate models;
* handles both the univariate and multivariate cases in a simple way;
* includes a wide range of statistical and graphical tools for exploratory analysis;
* estimates spatial and temporal dependence with various statistical tools;
* provides a large set of heuristic and stochastic prediction methods;
* handles both conditional and unconditional stochastic simulation methods;
* includes detailed documentation and illustrative examples for newcomers;
* includes comprehensive low-level functions for building user-defined functions.

As it stands, it covers the essential topics in spatial and space-time statistics and geostatistics. 
Thanks to its polyvalence and its ease of use, **Spasta.jl** is intended to be useful both for scientists 
and for educational purposes in related fields.

## Getting started

[&uarr;](#top)
The essential information needed to use the various functions properly can be accessed using the regular help. Type `? funcname` in the Julia REPL to access it, where `funcname` is the name of the function for which help is required. Typing `content();` in the Julia REPL displays a list of all available functions organized by themes. 

Great care has been taken to document each function as clearly as possible, with details about the format of its arguments and its returns, along with some simple examples. More elaborate [examples](../examples/index.md) that combine the use of these functions with selected [datasets](../datasets/index.md) also illustrate the use of **Spasta.jl** for real-world case studies.

## Notational conventions

[&uarr;](#top)
As **Spasta.jl** includes more than a hundred distinct functions that revolve around the same spatial and space-time topics, the notation has been standardized as much as possible for the names and the formats of the function's arguments and returns.

### Coordinates and values

For purely spatial data, coordinates and values are jointly given as `(c,z)` for a single variable (univariate case), where `c` is a `n` by `ndim` array, with `n` the number of spatial locations and `ndim` the dimension of the space (with no restriction on `ndim` value), while `z` is a vector of length `n`. 

For space-time data, the last column of `c` corresponds to time instants. The distinction between the spatial and space-time cases is made using a boolean keyword argument `st=true` or `st=false` in functions where this distinction is relevant for a proper handling of the coordinates.

When several variables are considered (multivariate case), coordinates and values are jointly given as `(c,z,idx)`, where `idx` is an index vector of positive integer values that contains the variable numbers (i.e., each number refers to a variable) with the same length as `z`. 

As data formats are expected to differ depending on the source of these data (e.g., coming from `*.csv` data files, exports of other programs, etc.), several functions are dedicated to the conversion of coordinates and values from and to these formats; type `content();` in the Julia REPL and look for the **DATA** section in the list.

### Positional and kewords arguments

In general, for functions (with very few exceptions), mandatory values/parameters for which the user is responsible are always provided as positional arguments (i.e., coordinates, values of a variable, etc.); default values are never assigned to these arguments. On the other hand, additional values/parameters are provided as keyword arguments, with default values systematically assigned to them. The default `missing` assignment to an argument can thus be used when this argument is not relevant for the problem (e.g., as for `idx=missing` in the univariate case).

## Package dependencies 

[&uarr;](#top)
**Spasta.jl** depends on a few essential packages (mainly **LinearAlgebra.jl**, **Markdown.jl**, **Plots.jl**, **SpecialFunctions.jl**, **StatsBase.jl**). However, it is as self-contained as possible to minimize dependencies when they are not essential. For this reason, it includes in-house and cherry-picked versions of a few classical functionalities that are typically found in dedicated packages like, among others, **Distributions.jl**, **Optim.jl**, **Statistics.jl**. Refer to these packages whenever you need more general implementations of these functionalities.

## Spasta.jl and BMELIB 

[&uarr;](#top)
Although **Spasta.jl** has been developed entirely from scratch without reusing code from other sources, it bears a resemblance to some parts of the [BMELIB](https://mserre.sph.unc.edu/BMElib_web/) library for Matlab. Clearly, this is not entirely coincidental. Users who are familiar with BMELIB should thus feel a bit at home when using **Spasta.jl**.

## (Co)variogram models

[&uarr;](#top)
A large number of functions in **Spasta.jl** are dedicated to the estimation and modeling of the (co)variogram for spatial and space-time data, as well as to the use of specific (co)variogram models for spatial and space-time predictions and simulations. This section first explains how these dedicated models are encoded in Julia functions. How these functions can be combined to build more elaborate models is described afterwards.

### Julia functions for (co)variogram models

For the sake of clarity, spatial variogram and covariogram models are defined in distinct functions, with one function for the variogram model and another one for its covariogram counterpart (if it exists). By convention, the name of a function for a variogram model ends with V (e.g., `expoV()`, `spherV()`),  while the name of a function for a covariogram model ends with C (e.g., `expoC()`, `spherC()`). To see a list of all available models, type `content();` in the Julia REPL and look for the **MODELS** section in the list.

If required, other models can easily be added as new functions (see the content of existing functions to understand how new ones should be written). For the sake of clarity, it is strongly recommended to follow a clear convention for the names of the corresponding (co)variogram functions, which should ideally end with the letter `V` for a variogram model and with the letter `C` for a covariogram model. To be fully compatible with other scripts that could be calling these new (co)variogram models, there are also some requirements for the arguments of these functions:

* first positional argument must be the distance `d`;
* second positional argument must be the variance `v` (or its equivalent effect for a variogram that has no covariogram counterpart);
* third argument (if needed) must be the range `r` (or its equivalent effect for a variogram that has no covariogram counterpart);
* additional positional arguments (if needed) can be used too;
* no keyword arguments can be used.

As an example, if the name of the new function is `mymodelV(d,v,r,k)`, the following equalities must hold true :

* `mymodelV(a*d,v,r,k) = mymodelV(d,v,r/a,k)`
* `mymodelV(d,a*v,r,k) = a*mymodelV(d,v,r,k)`

The function must return (co)variogram values of the same type (i.e., Number, Vector or Array) and with the same dimensions as the argument `d`.

For space-time (co)variogram models, a strict standardization is more difficult. However, as with purely spatial models, it is highly advised to respect some general rules for ensuring full compatibility with other scripts that use them. Currently, some space-time covariogram models have been included for the sake of illustration (again, type `content();` in the Julia REPL and look for the **MODELS** section in the list). Their names end with the letters `CST` (standing for Space-Time Covariogram) and with the following requirements for their arguments:

* first positional argument must be the spatial distance `ds`;
* second positional argument must be the time increment `dt` (in absolute value);
* third positional argument must be the variance `v`;
* additional positional arguments refer to the parameters of the model;
* no keyword arguments can be used.

Users are encouraged to add their own custom space-time models as new functions. Again, see the existing functions for guidance on writing new ones.

### Using and combining (co)variogram models

Doing stochastic predictions and simulations involves converting space(-time) coordinates to matrices and vectors of (co)variogram values by relying on (co)variogram models. This conversion is handled by dedicated functions (e.g., the `coord2K()` function, among others), which in turn are used in other functions that handle predictions and simulations (e.g., the `kriging()` and `simuchol()` functions, among others). Using **Spasta.jl** does not require to understand the architecture of this processing chain. However, it is important to understand that this processing is possible thanks to the encoding of each space(-time) models using three arguments that are shared by these functions, namely:

* `modname`: a vector of strings, where each string contains the name of a basic (co)variogram model as encoded in a dedicated function (see the previous section);
* `modpar`: a vector of vectors, where each inner vector contains the values of the parameters for the corresponding (co)variogram model as listed in `modname`;
* `A`: in the multivariate case, a vector of positive definite arrays that encode the (co)variances matrices of the Linear Model of Coregionalization (LMC); see the `coregfit()` function for more details.

The content of the `modname`, `modpar` and `A` arguments covers a wide range of distinct cases, including arbitrary combinations of the following ones:

* single model versus nested models;
* univariate model versus multivariate model;
* spatial model versus space-time model.

From the simplest to the most complex case, a few examples illustrating some of these combinations are given below.

#### 1. single univariate spatial model

This is the simplest possible case, where there is a single string for `modname` and a single inner vector for `modpar`. E.g., for an exponential variogram model `expoV` with parameters `v=1.5` and `r=2`, this results in:

* `modname=["expoV"]` or `modname="expoV"`
* `modpar=[[1.5,2]]` or `modpar=[1.5,2]`

The abridged syntax (where outer brackets are omitted) is implemented for the sake of convenience, with the constraint that both `modname` and `modpar` should use the same (abridged or not) syntax. Pay attention to the elements in `modpar` that are separated by a comma and not by a simple white space, as `modpar` is a vector.

#### 2. nested univariate spatial model

When several (co)variogram models are summed up, this leads to the definition of a nested model, commonly used when several spatial processes with distinct dependence structure are acting together. E.g., by now adding a nugget effect variogram `nugV` with parameter `v=0.5`, this gives:

* `modname=["nugV","expoV"]`
* `modpar=[0.5,[1.5,2]]` 

#### 3. nested multivariate spatial model

In the multivariate case, the spatial dependence between variables is encoded in a LMC, so that variances that normally correspond to the first parameter of the (cross-)(co)variograms are encoded in `A` instead of being encoded in `modpar`. E.g., let us assume two variables with the same nugget effect and exponential variogram models as above (with same parameters too). If these variables are uncorrelated, this gives:

* `modname=["nugV","expoV"]`
* `modpar=[1,[1,2]]` 
* `A[1]=[0.5 0; 0 0.5] ; A[2]=[1.5 0;0 1.5]`

The values `v=0.5` and `v=1.5` are now encoded on the diagonal of `A[1]` and `A[2]`, respectively, so that the corresponding parameter in `nugV` and `expoV` will be ignored and can be set to any other valid value except 0 (here, it has been set equal to one in `modpar`). Typically, the values in `A` are the results of a dedicated estimation procedure (see the `coregfit()` function for more details). 

#### 4. single univariate space-time model

Space-time models can possibly rely on the notion of space-time separability, so that (co)variogram models that are used for the spatial case can be combined here. When this is not possible, dedicated functions should be used instead.

A single space-time separable model is encoded in `modname` by juxtaposing covariogram names using `/` as delimiter, while `modpar[1]` refers to a unique value for the variance `v`. E.g., suppose that there is a spatial dependence (as modeled using `expoC` in space with `r=2`), but no temporal dependence (so `nugC` is used in time). This gives

* `modname="expoC/nugC"`
* `modpar=[1.2,2]`

using the abridged syntax (as there is a single space-time model here), where `modpar[1]=v=1.2` is the variance, while `modpar[2]=r=2`. As another illustration, let us consider now a temporal dependence as modeled with `gaussC` with parameter `r=3`. Using the same value `v=1.2` as before, this gives now

* `modname="expoC/gaussC"`
* `modpar=[1.2,2,3]`

In both examples, the value for `v` is stored a single time in `modpar[1]`. It is worth noting that purely spatial and purely temporal models can be used as well. E.g., 

* `modname="expoC/"`
* `modpar=[1.2,2]`

is a purely spatial exponential covariogram, while

* `modname="/gaussC"`
* `modpar=[1.2,2,3]`

is a purely temporal Gaussian covariogram. Both cases lead here to invalid (i.e. not positive definite) space-time covariogram models, but doing so is relevant when purely spatial and temporal models are combined with other models (see next section).

For a non-separable space-time model, the previous discussion is not relevant, of course, and one should thus directly refer to a dedicated function. For the sake of illustration, let us consider the `gaussCST()` function with parameters `v=1, rs=2, rt=3`. This gives

* `modname="gaussCST"`
* `modpar=[1,2,3]`

using the abridged syntax (as again there is a single model here).

#### 5. single multivariate space-time model

A single univariate space-time model can easily be extended to the multivariate case by using the LMC with the additional `A` argument. E.g., let us assume two variables with a space-time separable model as above, with the same parameters for both variables. If these variables are uncorrelated, this gives

* `modname="expoC/nugC"`
* `modpar=[1,2]`
* `A=[1.2 0; 0 1.2]`

where the variance initially stored in `modpar[1]` is now stored on the diagonal of `A`, so that `modpar[1]` will be discarded and can be set to any other valid value except 0 (here, it has been set equal to one). Note that `modname`, `modpar`, and `A` as given above rely on the abridged syntax, but using

* `modname=["expoC/nugC"]`
* `modpar=[[1,2]]`
* `A=[[1.2 0; 0 1.2]]`

is fine too, as long as `modname`, `modpar` and `A` use the same (abridged or not) syntax.

#### 6. nested univariate space-time model

As with the nested univariate spatial model, separable and non-separable space-time models can be summed up by encoding them in `modname` and `modpar` vectors. E.g., by considering two separable space-time models as before, this gives:

* `modname=["expoC/nugC","expoC/gaussC"]`
* `modpar=[[1.2,2],[1.2,2,3]]`

Note that even if each single model is space-time separable, this is not the case for their sum. One could also sum separable models with non-separable models in the same way. Finally, it is worth noting that a nested model can also include a combination of purely spatial and temporal models, thus leading to valid (i.e. positive definite) space-time covariogram models if proper care is taken. E.g., the following model is valid:

* `modname=["nugCST","expoC/","/spherC"]`
* `modpar=[vnug,[vexpo,rexpo],[vspher,rspher]]`

where `vnug, vexpo, vspher` are the variances, while `rexpo` and `rspher` are the ranges of the purely spatial and purely temporal exponential and spherical covariograms, respectively.

#### 7. nested multivariate space-time model

Finally, and similarly to the nested multivariate spatial model, our previous nested univariate space-time model can be extended to the multivariate case. Again, assuming that two variables have the same space-time covariogram models (with the same parameters) and are uncorrelated, this gives

* `modname=["expoC/nugC","expoC/gaussC"]`
* `modpar=[[1,2],[1,2,3]]`
* `A[1]=[1.2 0; 0 1.2] ; A[2]=[1.2 0;0 1.2]`

where the values for the variances of the two models are stored in `A[1]` and `A[2]`, so that the corresponding parameters in `modpar` will be discarded and can be set to any other valid value except 0 (here, both have been set to one).

### A final warning about model validity

Building meaningful spatial and space-time (co)variogram models is not necessarily a trivial task. When doing so, care should be taken to ensure that the resulting models are valid. Checking for (co)variogram validity is outside the scope of **Spasta.jl**, and no unit testing has been designed for that task. Carefully check the way your space(-time) model is built and stick to well-documented approaches. If errors occur, first check for common mistakes: (i) covariogram and variogram models have been mixed up, (ii) variograms are used in functions where only covariograms can be used, and (iii) values for the parameters are not valid.
