# Simulation : randgaussmult - draw random vectors from the multivariate Gaussian distribution

""" 
    z=randgaussmult(n,ndim;m=missing,V=missing,algo="pseudo")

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
* algo : string -- algorithm used for the random draws (default value is "pseudo")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use quasi-random numbers

If m and/or V are missing, their values are set to `m=zeros(ndim)`
and `V=diagm(ones(ndim))`, respectively, thus corresponding to the 
standard ndim-variate Gaussian distribution for independent variables.

### Examples

* Generate 1000 random vectors from the standard bivariate Gaussian distribution with correlation equal to 0.8:
```julia-repl
julia> n=1000; ndim=2; z=randgaussmult(n,ndim;V=[1 0.8;0.8 1]);
       using Plots; h=scatter(z[:,1],z[:,2]);
       plot!(h;xlims=[-3,3],ylims=[-3,3],legend=false); 
       display(h);
```

* Do the same using quasi-random numbers:
```julia-repl
julia> n=1000; ndim=2; z=randgaussmult(n,ndim;V=[1 0.8;0.8 1],algo="quasi");
       using Plots; h=scatter(z[:,1],z[:,2])
       plot!(h;xlims=[-3,3],ylims=[-3,3],legend=false); 
       display(h);
```

### Dates & authors

* Modified August 27, 2026 -- Created February 24, 2026
* Patrick Bogaert

""" 
function randgaussmult(n,ndim;m=missing,V=missing,algo="pseudo")

    ### Check for inputs

    if algo=="quasi" && n>2^32-1
        @warn("randgaussmult [quasi] : sequences longer than 2^32-1 are padded with pseudo-random numbers.")
    end

    if algo=="quasi" && (ndim<1 || ndim>=21201)
        @error("randgaussmult [quasi] : dimension must be in [1,21201).")
        return
    end

    if ismissing(ndim) && ismissing(m) && ismissing(V)
        @error("randgaussmult ; either ndim of (m,V) should be specified.")
        return
    end

    ### Set default value for m and V if missing

    if ismissing(m)
        m=zeros(ndim)
    else
        dim_m=length(m)
        if dim_m !==ndim
            @error("randgaussmult : dimension of m is not consistent with ndim.")
            return
        end
    end

    if ismissing(V) 
        V=diagm(ones(ndim))
    else
        (dim_V1,dim_V2)=size(V)
        if (dim_V1 !== ndim) || (dim_V1 !== dim_V2)
            @error("randgaussmult : dimensions of V are not consistent with ndim.")
            return
        end 
    end

    L=cholesky(Symmetric(V)).L  # Symmetric() is making sure cholesky() won't choke

    if algo=="pseudo"           # using pseudo-random numbers
        r=randn(ndim,n)
    end

    if algo=="quasi"            # using pseudo-random numbers
        r=randsobol(n,ndim)         # generate Sobol sequence of length n
        r=gaussinv.(r)              # transform from uniform to Gaussian
        r=r'                        # convert to (ndim,n) array
    end

    ### Delete non-processable values and pad with new ones if needed

    _sanitizerand!(r)

    ### Do the transform to the requested multivariate Gaussian

    z=L*r+kron(m,ones(1,n))
    z=z'

    return z
end

#------------------ Function for checking the validity
"""
    _sanitizerand!(r)

Undocumented function used by the `randgaussmult()` function only.

"""
function _sanitizerand!(r)

    ### Identify possible non-processables values

    (n,ndim)=size(r)        # get dimensions
    sumr=sum(r,dims=2)      # sum over columns
    idx= isfinite.(sumr) .&& (.!isnan.(sumr))   # index of not (-Inf,Inf,NaN) values
    idx=idx[:]              # convert idx from matrix to vector
    r=r[idx,:]              # keep only correct r coordinates
    nr=size(r,1);           # new (possible reduced) dimension for r

    ### Build new subset of valid values if needed

    flag=0
    if nr<n
        flag=1
        radd=Array{Float64}(undef,n-nr,ndim)
        count=0
        while nr<n
            count=count+1
            ri=rand(1,ndim)         # generate a new uniform coordinate
            ri=gaussinv.(ri)        # transform from uniform to Gaussian
            sumri=sum(ri,dims=2)    # sum over a single line here
            sumri=sumri[1]          # extract result as a scalar
            if isfinite(sumri) && (!isnan(sumri))   # if not (-Inf,Inf,NaN) value
                radd[count,:]=ri                        # store the coordinate
                nr=nr+1                                 # update nr
            end
        end
    end

    ### Pad with new subset of valid values if needed

    if flag==1
        r=[r;radd]      # pad deleted coordinates with new ones
    end

    return r
end
