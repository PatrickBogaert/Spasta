# Covariography : cz2vaco - barebone estimation of (co)variogram or other functionals

"""
    (d,vaco,o)=cz2vaco(c,z,cl,f)

Barebone computation of the variogram, covariogram (or other functionals)
without the bells and whistles of the `variogram()` and `covariogram()` functions 
(no unit tests for the arguments, no angle interval in 2D, no space-time case).

As this function is using a double loop over the pairs of locations and 
avoids the storage of a possibly large distance matrix, it has minimum
memory requirements and is thus more appropriate for very large data sets.

The sample mean of z is automatically subtracted prior to all computations.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- sample values at these locations
* cl : vector (nc+1) -- bounds for the nc distance intervals
* f : function -- anonymous function of a pair of z values (see below)
* d : vector (nc) -- mean distance in the nc intervals
* vaco : vector (nc) -- estimated (co)variogram values
* o : vector (nc) -- number of pairs in the nc intervals

The anonymous function could be arbitrarily chosen by the user. Some
classical cases are :
* for the variogram estimation : f = (z1,z2) -> 0.5*(z1-z2).^2
* for the covariogram estimation : f = (z1,z2) -> z1*z2
* for the madogram estimation : f = (z1,z2) -> abs(z1-z2)

For the pairs selection, each distance interval is open on the left and closed 
on the right, i.e. with (cl[i],cl[i+1]] for the ith interval.

### Examples

* For the variogram estimation, e.g., the `variogram()` and `cz2vaco()` functions 
  yield the same returns : 
```julia-repl
julia> c=rand(100,2); z=randn(100); cl=collect(0:0.1:0.6);
       (d1,va1,o1)=variogram(c,z,cl);
       f=(z1,z2) -> 0.5*(z1-z2).^2; (d2,va2,o2)=cz2vaco(c,z,cl,f);
       display([d1 d2 va1 va2 o1 o2])
```

### Dates & authors

* Modified April 14, 2026 -- Created April 04, 2026
* Patrick Bogaert

"""
function cz2vaco(c,z,cl,f)
    
    nc=length(cl)-1    # number of intervals
    n=size(c,1)        # number of locations

    d=zeros(nc+1)      # initialize vectors
    vaco=zeros(nc+1)
    o=zeros(nc+1)

    z=z.-mean(z)        # use zero-mean values

    for i in 1:n-1      # double loop over all pairs of locations
        for j in i+1:n
            dij=sqrt(sum((c[i,:].-c[j,:]).^2))  # Euclidean distance
            idx=sum((dij.>cl))                  # index of distance interval
            o[idx]+=1
            d[idx]+=dij
            vaco[idx]+=f(z[i],z[j])
        end
    end
    
    d=d[1:nc]           # delete last extra interval 
    vaco=vaco[1:nc]
    o=o[1:nc]

    d=d./o              # compute mean distance
    vaco=vaco./o        # compute mean values

    return d,vaco,o
end
