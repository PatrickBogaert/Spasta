# Prediction : invdist - predict using inverse distance weighting

""" 
    zk=invdist(ck,c,z,dmax,nmax,pow;st=false,sc=missing,verb=false)

Inverse distance weighting prediction at a set of locations using 
surrounding values in a neighbourhood. Weights are proportional to 
the inverse of a power of the Euclidean distances/time increments between 
prediction locations and surrounding locations where values are at hand.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* dmax : scalar -- maximum radius for the neighbourhood
* nmax : scalar -- maximum number of closest locations
* pow : scalar -- power for the inverse of the distance
* zk : vector (nk) -- predicted values at ck locations 

For prediction locations with an empty neighbourhood, predicted 
values are set to missing. Note that pow=Inf and pow=0 are limit
cases that correspond to the nearest-neighbour and moving 
arithmetic average methods, respectively. Do refer to the
`nearestneigh()` function when pow=Inf.

### Optional arguments
     
* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)
* verb : boolean -- verbose mode; if true, print the count of predicted values (default value is false)

### Examples

* Let us first define some initial arguments (ck,c,z) and parameters:
```julia-repl
julia> ck=[0.5 0.5]; c=rand(10,2); z=randn(10);
       dmax=0.5; nmax=5; 
```
 
* To predict using weights proportional to (1/distance)^2:
```julia-repl
julia> zk=invdist(ck,c,z,dmax,nmax,2); display(zk);
```

* To predict using all values up to radius dmax:
```julia-repl
julia> zk=invdist(ck,c,z,dmax,Inf,2); display(zk);
```

* To predict using at most nmax closest values:
```julia-repl
julia> zk=invdist(ck,c,z,Inf,nmax,2); display(zk);
```

* To predict using a moving arithmetic average:
```julia-repl
julia> zk=invdist(ck,c,z,dmax,nmax,0); display(zk);
```

### Dates & authors

* Modified August 10, 2026 -- Created February 10, 2026
* Patrick Bogaert

""" 
    function invdist(ck,c,z,dmax,nmax,pow;st=false,sc=missing,verb=false)

    ### Check for issues with parameters

    if isinf(pow)
        @error("invdist : for cases with pow=Inf, use the nearestneigh() function.")
    end

    ### Do unit tests and get dimensions

    (c,z,_,_,_)=UT_czidx("invdist",c,z,[],st)
    (ck,c,nk,_,_)=UT_c1c2("invdist",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="invdist")
        end

        c0=ck[i,:]          # extract coordinates of ith location
        c0=reshape(c0,1,:)  # make sure this is 1 by ndim array (ndim not specified)
        (idx,d)=neighbours(c0,c,dmax,nmax;st,sc)
        if !isempty(idx)    # if at least one location in neighbourhood
            zidx=z[idx]          # select corresponding values
            if minimum(d)==0     # if closest distance is equal to 0
                is0=(d.==0)      # identify locations with null distance
                zidx0=zidx[is0]
                zk[i]=sum(zidx0)/length(zidx0) # set mean of corresponding values
            else
                w=(./(1,d)).^pow # calculate the weights
                w=w./sum(w);     # normalize the weights
                zk[i]=w'*zidx;   # compute the weighted average
            end
        end
    end

    return zk
end

