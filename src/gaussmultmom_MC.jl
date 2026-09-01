# Stats : gaussmultmom_MC - Monte Carlo estimation of moments for the multivariate Gaussian

""" 
    fmean=gaussmultmom_MC(f;m=missing,V=missing,n=10^6,algo="pseudo")

Compute the value of a chosen joint moment of the multivariate Gaussian 
probability density function (pdf) using a Monte Carlo (MC) approach.

### Arguments and returns

* f : function -- applied on the Gaussian vector ; argument of f is a tuple (ndim), return is a scalar (see below)
* fmean : scalar -- computed value for the moment E[f[Z]]

### Optional arguments

* m : vector (ndim) -- means of the multivariate Gaussian (default value is missing)
* V : array (ndim,ndim) -- covariance matrix of the multivariate Gaussian (default value is missing)
* n : scalar -- number of random vectors drawn for the MC estimation (default value is 10^6)
* algo : string -- algorithm used for the random draws (default value is "pseudo")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use quasi-random numbers

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

Using quasi-random numbers (as coming here from the `randsobol()` function) does reduce 
in general the variance of the F estimate, with a rate of convergence close to O(1/n), 
while this rate is O(1/sqrt(n)) when pseudo-random numbers are used.

### Examples

For the bivariate gaussian distribution, some examples of moments:

* For the standard Gaussian, compute the marginal moment E[Z1^2]=1 :
```julia-repl 
julia> f=(z1,z2) -> z1^2; 
       fmean=gaussmultmom_MC(f); display(fmean);
```

* When m=[1,1], compute the joint moment E[Z1+Z2]=2: 
```julia-repl 
julia> f=(z1,z2) -> z1+z2; 
       fmean=gaussmultmom_MC(f;m=[1,1]); display(fmean);
```

*  When m=[0,0] and corr(Z1,z2)=0.5, compute the joint moment E[Z1\\*Z2]=0.5:
```julia-repl 
julia> f=(z1,z2) -> z1*z2; 
       fmean=gaussmultmom_MC(f;V=[1 0.5;0.5 1]); display(fmean);
```

*  Do the same using quasi-random numbers:
```julia-repl 
julia> f=(z1,z2) -> z1*z2; 
       fmean=gaussmultmom_MC(f;V=[1 0.5;0.5 1],algo="quasi"); display(fmean);
```

### Dates & authors

* Modified August 29, 2026 -- Created April 04, 2026
* Patrick Bogaert

""" 
function gaussmultmom_MC(f;m=missing,V=missing,n=10^6,algo="pseudo")

    ### get number of dimensions from number of f arguments

    ndim=first(methods(f)).nargs -1     # get number of arguments for f

    ### Check for inputs
    
    if algo=="quasi" && n>2^32-1
        @warn("gaussmultmom_MC [quasi] : sequences with n>2^32-1 are padded with pseudo-random numbers.")
    end

    if algo=="quasi" && ndim>=21201
        @error("gaussmultmom_MC [quasi] : dimension must be in [1,21201)")
        return
    end

    ### Convert m and V to arrays if ndim=1 and not missing

    if ndim==1 && !ismissing(m)
        m=reshape([m],1,1)
    end
    if ndim==1 && !ismissing(V)
        V=reshape([V],1,1)
    end

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    else
        dim_m=length(m)
        if dim_m !==ndim
            @error("gaussmultmom_MC : dimension of m is not consistent with f.")
            return
        end
    end

    if ismissing(V) 
        V=diagm(ones(ndim))
    else
        (dim_V1,dim_V2)=size(V)
        if (dim_V1 !== ndim) || (dim_V1 !== dim_V2)
            @error("gaussmultmom_MC : dimensions of V are not consistent with f.")
            return
        end 
    end

    ### Do Monte Carlo estimation

    if ndim==1
        z=randn(n)*sqrt(V[1]).+m[1]         # simulate n values
        fmean=map(f,z)
        fmean=mean(fmean)
    else
        z=randgaussmult(n,ndim;m,V,algo)    # simulate n random vectors
        n=size(z,1)                         # check if n changed (when using algo="quasi")
        fmean=0
        for i in 1:n
            fmean+=f(z[i,:]...)             # apply the function on each simulated vector
        end
        fmean=fmean/n
    end

    ### Returns

    return fmean
end
