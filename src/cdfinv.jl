# Stats : cdfinv - quantile of a distribution by inversion

""" 
    q=cdfinv(p,z,F)

Compute the quantile of a distribution by inverting its discretely defined 
cumulative distribution function (cdf) for a given probability p. Inversion
requires that F[1]=0 and F[end]=1 for a proper inversion whatever the value 
of p in [0,1].

### Arguments and returns

* p : scalar/vector/array -- probabilities for which the quantiles are sought
* z : vector (n) -- sorted values for which the cdf values are known
* F : vector (n) -- cdf values at z 
* q : scalar/vector/array -- quantiles associated with the probabilities p

The function operates on scalar, vector and array of any dimensions 
for p and returns q of same dimensions.

### Examples

* Generate a random vector of 10 values from the cdf of the [0,1] uniform cdf :

```julia-repl 
julia> z=[0;1]; F=[0;1]; q=cdfinv(rand(10),z,F);
```

* Generate a random array of 5 × 5 values using the discretized standard Gaussian cdf :

```julia-repl 
julia> z=collect(-5:0.2:5); F=gausscdf.(z;m=0,v=1); F[1]=0; F[end]=1;
       q=cdfinv(rand(5,5),z,F);
```

### Dates & authors

* Modified April 20, 2026 -- Created February 22, 2026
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

    if !isequal(F[1],0) || !isequal(F[end],1)
        @error("cdfinv : cdf is not equal to 0/to 1 for minimum/for maximum values of z.")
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
