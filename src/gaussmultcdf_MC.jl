# Stats : gaussmultcdf_MC - Monte Carlo estimation of the multivariate Gaussian cdf

""" 
    F=gaussmultcdf_MC(ub;m=missing,V=missing,n=Int(1e6),tol=1e-3,verb=false)

Compute the value of the multivariate Gaussian cumulative distribution 
function (cdf) using a Monte Carlo (MC) approach. An estimation of the  
standard deviation on the computed cdf value F is given by sqrt(F*(1-F)/n)).

### Arguments and returns

* ub : vector (ndim) -- upper bounds for computing the cdf
* F : scalar -- multivariate integral of the pdf from -Inf to ub values
* verb : boolean -- verbose mode ; if true, print value and  (default value is false)

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)
* n : scalar -- number of random vectors drawn for the MC estimation (default value is Int(1e6))
* tol : scalar -- maximum admissible standard error on the F estimation (default value is 1e-3)

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

### Examples

* Compute P(Z1<0 and Z2<0)=0.25 for the standard (Z1,Z2) bivariate Gaussian distribution
```julia-repl
julia> F=gaussmultcdf_MC([0;0])
```

* Compute the marginal probability P(Z1<0)=0.5 from the same distribution
```julia-repl
julia> F=gaussmultcdf_MC([0;Inf])
```

### Dates & authors

* Modified April 14, 2026 -- Created February 24, 2026
* Patrick Bogaert

""" 
function gaussmultcdf_MC(ub;m=missing,V=missing,n=Int(1e6),tol=1e-3,verb=false)

    ndim=length(ub)              # get number of dimensions

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    else
        dim_m=length(m)
        if dim_m !==ndim
            @error("gaussmultcdf_MC : dimension of m is not consistent with ub.")
            return
        end
    end

    if ismissing(V) 
        V=diagm(ones(ndim))
    else
        (dim_V1,dim_V2)=size(V)
        if (dim_V1 !== ndim) || (dim_V1 !== dim_V2)
            @error("gaussmultcdf_MC : dimensions of V are not consistent with ub.")
            return
        end 
    end

    ### Convert m and V to arrays if ndim=1 and not missing

    if ndim==1 && !ismissing(m)
        m=reshape([m],1,1)
    end
    if ndim==1 && !ismissing(V)
        V=reshape([V],1,1)
    end

    ### Do Monte Carlo estimation

    if ndim==1
        z=randn(n)*sqrt(V[1]).+m[1] # simulate n values
        F=sum(z.<ub)/n              # caculate proprtion of values < ub

    else
        z=gaussmultrand(n,ndim;m,V) # simulate n random vectors
        idx=ones(n)                 # initialize boolean index to 1
        for i in 1:ndim             # loop over the dimensions
            isout=z[:,i].>ub[i]     # identify vectors out of interval
            idx[isout].=0           # set corresponding index to 0
        end
        F=sum(idx)/n                # count the number of valid vectors
    end

    err=sqrt(F*(1-F)/n)             # standard error on the estimated cdf value
    
    if verb==true
        printstyled("n=$n, tol=$tol : ";color=:blue)
        println("F=$F, err=$err")
    end
    
    if err>tol
        @warn("gaussmultcdf_MC : standard error on F exceeds tol ; increase n or tol.")
    end

    if verb==true
        return F,err
    else
        return F
    end

end
