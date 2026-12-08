# Stats : gaussmultprob_MC - Monte Carlo estimation of probability for the multivariate Gaussian

""" 
    p=gaussmultprob_MC(lb,ub;m=missing,V=missing,n=10^6,tol=1e-3,verb=false,algo="pseudo",)

For a multivariate Gaussian distribution, compute the probability p that a 
vector lies in a rectangular domain as estimated from a Monte Carlo (MC)
approach.

### Arguments and returns

* lb : vector (ndim) -- lower bounds for the rectangular domain
* ub : vector (ndim) -- upper bounds for the rectangular domain
* p : scalar -- probability of lying in the rectangular domain

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)
* n : scalar -- number of random vectors drawn for the MC estimation (default value is 10^6)
* tol : scalar -- maximum admissible standard error on the p estimation (default value is 1e-3)
* verb : boolean -- verbose mode; if true, print value p and error on p (default value is false)
* algo : string -- algorithm used for the random draws (default value is "pseudo")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use quasi-random numbers

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

An estimation of the error on the true probability is calculated using 
the standard deviation s=sqrt(p\\*(1-p)/n)) so that [p-1.96\\*s,p+1/96\\*s] 
is an approximate 95% confidence interval for that true probability.

Using quasi-random numbers (as coming here from the `randsobol()` function) does reduce 
in general the variance of the p estimate, with a rate of convergence close to O(1/n), 
while this rate is O(1/sqrt(n)) when pseudo-random numbers are used. The error is 
calculated here for pseudo-random numbers only.

Obviously, the values of the cumulative distribution function are obtained as as 
particular case by setting lower bounds values equal to -Inf.

### Examples

* Compute P(Z1<0 and Z2<0)=0.25 for the standard (Z1,Z2) bivariate Gaussian distribution:
```julia-repl
julia> p=gaussmultprob_MC([-Inf,-Inf],[0,0]); display(p);
```

* Compute the marginal probability P(Z1<0)=0.5 from the same distribution:
```julia-repl
julia> p=gaussmultprob_MC([-Inf,-Inf],[0,Inf]); display(p);
```

* Do the same using quasi-random numbers:
```julia-repl
julia> p=gaussmultprob_MC([-Inf,-Inf],[0,Inf];algo="quasi"); display(p);
```

### Dates & authors

* Modified November 24, 2026 -- Created February 24, 2026
* Patrick Bogaert

""" 
function gaussmultprob_MC(lb,ub;m=missing,V=missing,n=10^6,tol=1e-3,verb=false,algo="pseudo")

    ### Check for inputs

    if algo=="quasi" && n>2^32-1
        @warn("gaussmultprob_MC [quasi] : sequences with n>2^32-1 are padded with pseudo-random numbers.")
    end

    ndim1=length(ub);
    ndim2=length(lb);
    if ndim1!=ndim2
         @error("gaussmultprob_MC : lower and upper bounds must be vectors of same size.")
        return
    else
        ndim=ndim1
    end

    if sum(lb .<= ub) != ndim
        @error("gaussmultprob_MC : lower bounds cannot exceed upper bounds.")
        return
    end

    if algo=="quasi" && ndim>=21201
        @error("gaussmultprob_MC [quasi] : dimension must be in [1,21201).")
        return
    end

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    else
        dim_m=length(m)
        if dim_m !==ndim
            @error("gaussmulprob_MC : dimension of m is not consistent with lb and ub.")
            return
        end
    end

    if ismissing(V) 
        V=diagm(ones(ndim))
    else
        (dim_V1,dim_V2)=size(V)
        if (dim_V1 !== ndim) || (dim_V1 !== dim_V2)
            @error("gaussmulprob_MC : dimensions of V are not consistent with lb and ub.")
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
        z=randn(n)*sqrt(V[1]).+m[1]         # simulate n values
        p=sum(z.>lb .&& z.<ub)/n            # caculate proprtion of values < ub

    else
        z=randgaussmult(n,ndim;m,V,algo)    # simulate n random vectors
        n=size(z,1)                         # check if n changed (when using algo="quasi")
        idx=ones(n)                         # initialize boolean index to 1
        for i in 1:ndim                     # loop over the dimensions
            isout=(z[:,i].>ub[i]).||(z[:,i].<lb[i])     # identify vectors out of interval
            idx[isout].=0                               # set corresponding index to 0
        end
        p=sum(idx)/n                        # count the number of valid vectors
    end

    err=1.96*sqrt(p*(1-p)/n)                #  width of the confidence interval
    
    if verb==true
        printstyled("gaussmultprob [$algo] - n=$n, tol=$tol : ";color=:blue)
        println("p=$p")
        printstyled("95% confidence interval for true probability : ";color=:blue)
        println("[$(p-err),$(p+err)]")
    end
    
    if err>tol && algo=="pseudo"
        @warn("gaussmultprob_MC : error on p is err=$err and exceeds tol=$tol ; increase n or tol.")
    end

    return p
end
