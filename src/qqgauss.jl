# Stats : qqgauss - quantile transform to Gaussian distribution

""" 
    z=qqgauss(y)

Empirical transfrom from a sample of an arbitrary distribution 
to corresponding quantiles of the standard Gaussian distribution.
See also the `qqgaussplot()` function for drawing the quantile-quantile
diagram.

### Arguments and returns

* y : scalar/vector/array -- sample values from an arbitrary distribution
* z : scalar/vector/array -- quantiles for the standard Gaussian distribution

### Examples

* Transform a sample drawn from the uniform distribution :

```julia-repl
julia> u=rand(100); z=qqgauss(u);
       using Plots; scatter(z,u,xlabel="z",ylabel="u")
```

* y=sort(y);plot(qqgauss(y),y) : classical quantile-quantile plot for checking normality

### Dates & authors

* Modified April 20, 2026 -- Created February 23, 2026
* Patrick Bogaert

""" 
function qqgauss(y)

    n=length(y)
    r=tiedrank(y)   # rank of the z values
    p=(r.-0.5)/n    # probability with continuity correction
    z=gaussinv.(p)  # inverse the gaussian cdf

    return z
end
