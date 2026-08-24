# Stats : pdf2cdf - cumulative distribution function by integration

""" 
    F=pdf2cdf(z,f;tol=1e-6)

Cumulative distribution function (cdf) of a discretely defined probability 
density function (pdf) using a trapezoidal integration rule. Integration 
is based on pairs of (z,f(z)) values, where f[1]=f[end]=0 for the closure 
of the pdf at the lower and upper bound of z.

### Arguments and returns

* z : vector (n) -- sorted values for which the pdf values are known
* f : vector (n) -- pdf values at z 
* F : vector (n) -- cdf values at z

### Optional arguments

* tol : scalar -- maximum admissible error for the integral of the pdf (default value is 1e-6)

### Examples

* Let us compute the cdf for a kernel density estimate from a sample :
```julia-repl
julia> (z,f)=kerneldensity(randn(100),0.4); F=pdf2cdf(z,f);
       using Plots; h=plot(z,[f F],label=["pdf" "cdf"]); display(h);
```

### Dates & authors

* Modified April 20, 2026 -- Created February 22, 2026
* Patrick Bogaert

""" 
function pdf2cdf(z,f;tol=1e-6)

    ### Check for inputs

    dz=diff(z)       # get spacing of z values
    if min(dz...)<0
        @error("pdf2cdf : values in z are not sorted in ascending order.")
        return
    end

    if f[1]!==0.0 || f[end]!==0.0
        @warn("pdf2cdf : pdf is not equal to 0 for minimum and/or maximum values of z.")
    end

    ### Trapezoidal integration of the pdf

    F=cumsum(0.5*dz.*(f[1:end-1]+f[2:end])) # do the integration

    F=[0.0;F]       # make sure F(z)=0 at minimum of z
    Fmax=F[end]     # get maximum values of F

    if (1-Fmax)>tol
        @warn("pdf2cdf : error on the integration from f is > tol ; check f or increase tol.")
    end

    F=F/Fmax        # make sure F(z)=1 at maximum of z

    return F
end
