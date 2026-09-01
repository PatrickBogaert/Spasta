# Stats : gaussmultcdf_MC - Monte Carlo estimation of the multivariate Gaussian cdf

""" 
    F=gaussmultcdf_MC(ub;m=missing,V=missing,n=10^6,tol=1e-3,verb=false,algo="pseudo",)

Compute the value of the multivariate Gaussian cumulative distribution 
function (cdf) using a Monte Carlo (MC) approach. An estimation of the  
error on F is calculated as twice the standard deviation for the computed 
value for F, as given by 2\\*sqrt(F*(1-F)/n)).

### Arguments and returns

* ub : vector (ndim) -- upper bounds for computing the cdf
* F : scalar -- multivariate integral of the pdf from -Inf to ub values

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)
* n : scalar -- number of random vectors drawn for the MC estimation (default value is 10^6)
* tol : scalar -- maximum admissible standard error on the F estimation (default value is 1e-3)
* verb : boolean -- verbose mode; if true, print value F and error on F (default value is false)
* algo : string -- algorithm used for the random draws (default value is "pseudo")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use quasi-random numbers

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

Using quasi-random numbers (as coming here from the `randsobol()` function) does reduce 
in general the variance of the F estimate, with a rate of convergence close to O(1/n), 
while this rate is O(1/sqrt(n)) when pseudo-random numbers are used. The error is 
calculated here for pseudo-random numbers only.

### Examples

* Compute P(Z1<0 and Z2<0)=0.25 for the standard (Z1,Z2) bivariate Gaussian distribution:
```julia-repl
julia> F=gaussmultcdf_MC([0,0]); display(F);
```

* Compute the marginal probability P(Z1<0)=0.5 from the same distribution:
```julia-repl
julia> F=gaussmultcdf_MC([0,Inf]); display(F);
```

* Do the same using quasi-random numbers:
```julia-repl
julia> F=gaussmultcdf_MC([0,Inf];algo="quasi"); display(F);
```

### Dates & authors

* Modified August 29, 2026 -- Created February 24, 2026
* Patrick Bogaert

""" 
function gaussmultcdf_MC(ub;m=missing,V=missing,n=10^6,tol=1e-3,verb=false,algo="pseudo")

    ### Check for inputs

    if algo=="quasi" && n>2^32-1
        @warn("gaussmultcdf_MC [quasi] : sequences with n>2^32-1 are padded with pseudo-random numbers.")
    end

    ndim=length(ub)              
    if algo=="quasi" && ndim>=21201
        @error("gaussmultcdf_MC [quasi] : dimension must be in [1,21201).")
        return
    end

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
        z=randgaussmult(n,ndim;m,V,algo)    # simulate n random vectors
        n=size(z,1)                         # check if n changed (when using algo="quasi")
        idx=ones(n)                         # initialize boolean index to 1
        for i in 1:ndim                     # loop over the dimensions
            isout=z[:,i].>ub[i]                 # identify vectors out of interval
            idx[isout].=0                       # set corresponding index to 0
        end
        F=sum(idx)/n                        # count the number of valid vectors
    end

    err=2*sqrt(F*(1-F)/n)           # twice the standard error on the estimated F value
    
    if verb==true
        printstyled("gaussmultcdf [$algo] - n=$n, tol=$tol : ";color=:blue)
        println("F=$F, err[pseudo]=$err")
    end
    
    if err>tol && algo=="pseudo"
        @warn("gaussmultcdf_MC : error on F is err=$err and exceeds tol=$tol ; increase n or tol.")
    end

    return F
end
