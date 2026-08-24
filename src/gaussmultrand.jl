# Simulation : gaussmultrand - draw random vectors from the multivariate Gaussian distribution

""" 
    z=gaussmultrand(n,ndim;m=missing,V=missing)

Generate random line vectors drawn from the multivariate Gaussian 
distribution using a Cholesky factorization of the covariance 
matrix.

### Arguments and returns

* n : scalar -- number of line vectors to be drawn
* ndim : scalar -- dimension of the multivariate pdf (with ndim>1)
* z : array (n,ndim) -- randomly drawn line vectors

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

### Examples

* Generate 100 random vectors from the standard bivariate Gaussian distribution with correlation equal to 0.8:

```julia-repl
julia> n=100; ndim=2; z=gaussmultrand(n,ndim;V=[1 0.8;0.8 1]);
       using Plots; h=scatter(z[:,1],z[:,2]); display(h);
```

### Dates & authors

* Modified April 22, 2026 -- Created February 24, 2026
* Patrick Bogaert

""" 
function gaussmultrand(n,ndim;m=missing,V=missing)

    ### Check for inputs

    if ndim==1
        @error("gaussmultrand : ndim should be >1 ; use `randn` for the univariate case.")
        return
    end

    if ismissing(ndim) && ismissing(m) && ismissing(V)
        @error("gaussmultrand ; either ndim of (m,V) should be specified.")
        return
    end

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    else
        dim_m=length(m)
        if dim_m !==ndim
            @error("gaussmultrand : dimension of m is not consistent with ndim.")
            return
        end
    end

    if ismissing(V) 
        V=diagm(ones(ndim))
    else
        (dim_V1,dim_V2)=size(V)
        if (dim_V1 !== ndim) || (dim_V1 !== dim_V2)
            @error("gaussmultrand : dimensions of V are not consistent with ndim.")
            return
        end 
    end

    L=cholesky(Symmetric(V)).L  # Symmetric() is making sure cholesky() won't choke
    r=randn(ndim,n)
    z=L*r+kron(m,ones(1,n))
    z=z'

    return z
end
