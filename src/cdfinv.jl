# Stats : cdfinv - quantile of a distribution by inversion

""" 
    q=cdfinv(p,z,F)

Compute the quantile of a distribution by inverting its discretely defined 
cumulative distribution function (cdf) for a given probability p. 

For a proper inversion whatever the value for p in [0,1], it is required 
that F[1]=0 and F[end]=1.

### Arguments and returns

* p : scalar/vector/array -- probabilities for which the quantiles are sought
* z : vector (n) -- sorted values for which the cdf values are known
* F : vector (n) -- cdf values at z 
* q : scalar/vector/array -- quantiles associated with the probabilities p

The function operates on scalar, vector and array of any dimensions 
for p and returns q of same dimensions.

### Examples

* Generate a random vector of 10 values from the cdf of the [0,1] uniform cdf:
```julia-repl 
julia> z=[0;1]; F=[0;1]; p=rand(10); q=cdfinv(p,z,F);
       display([q p]);
```

* Generate a random array of 5 × 5 values using a discretized Gaussian cdf:
```julia-repl 
julia> z=collect(-5:0.1:5); F=gausscdf.(z;m=0,v=1); 
       F[1]=0; F[end]=1;
       p=rand(5,5); q=cdfinv(p,z,F);
       display(q); display(p);
```

### Dates & authors

* Modified November 28, 2026 -- Created February 22, 2026
* Patrick Bogaert

""" 
function cdfinv(p,z,F)

    ### Check for inputs

    dz=diff(z)          # get spacing of z values
    dF=diff(F)          # get differences of F values
    if min(dz...)<0 || min(dF...)<0
        @error("cdfinv : values in z and/or F are not sorted in ascending order.")
        return
    end

    if min(p...)<F[1] || max(p...)>F[end]
        @error("cdfinv : values in p are not in the range of F; inversion is not possible.")
        return
    end

    if isa(p,Number)    # convert to an array if pk is scalar
        p=[p]
        flag=1          # keep track of the conversion
    else
        flag=0
    end

    ### Get dimensions

    q=copy(p)           # make a copy of pk for setting dimensions of zk
    n=length(p)         # get total number of elements in nk

    ### Compute the quantiles

    T=[F z]
    for i in eachindex(p)     # iterate over pk using single indexing
       q[i]=interp1D(p[i],T)  # get zk values by inverting the cdf
    end

    ### Convert back to scalar if flag==1

    if flag==1
        q=q[1];
    end

    return q
end
