# Stats : gaussmultpdf - multivariate Gaussian probability density function

""" 
    f=gaussmultpdf(z;m=missing,V=missing)

Values of the multivariate Gaussian probability density function 
(pdf) for a set of random line vectors of dimension ndim each.

### Arguments and returns

* z : array (n,ndim) -- random line vectors for which the pdf is computed
* f : vector (n) -- pdf values for the line vectors in z

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

### Examples

* Value of the bivariate standard Gaussian pdf at the location (0,0) of its mode :

```julia-repl
julia> f=gaussmultpdf([0 0]); display(f);
```

### Dates & authors

* Modified April 21, 2026 -- Created February 23, 2026
* Patrick Bogaert

""" 
function gaussmultpdf(z;m=missing,V=missing)

    ### Check for inputs

    if isa(z,Number) || isa(z,Vector)
        @error("gaussmultpdf : z must be an array ; use the `gausspdf()` function for a single variable.")
        return
    end

    ### Get dimensions

    (n,ndim)=size(z)

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    end

    if ismissing(V)
        V=diagm(ones(ndim))
    end

    ### Loop over the lines in z

    f=Vector{Float64}(undef,n)

    A=((2*pi)^(ndim/2))*sqrt.(det(V))
    invA=1/A
    invV=inv(V)

    for i in 1:n
        zi_minusm=z[i,:]-m
        f[i]=exp.(-0.5*zi_minusm'*invV*zi_minusm)
    end
    f=f*invA

    return f
end




