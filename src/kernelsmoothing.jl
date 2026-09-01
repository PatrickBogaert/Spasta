# Prediction : kernelsmoothing - predict using a Gaussian kernel smoother

""" 
    zk=kernelsmoothing(ck,c,z,dmax,nmax,s;st=false,sc=missing,verb=false)

Kernel smoothing prediction at a set of locations using known 
values of the variable in a spatial neighbourhood. Weights 
are proportional to the values of the Gaussian pdf evaluated
at the Euclidean distances/time increments between prediction locations 
and surrounding locations where values are at hand.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* dmax : scalar -- maximum radius for the neighbourhood
* nmax : scalar -- maximum number of closest locations
* s : scalar -- length scale parameter defining the amount of smoothing
* zk : vector (nk) -- predicted values at ck locations 

The length scale parameter corresponds to the standard deviation
of the Gaussian pdf. Setting dmax=4*s is reasonable as weights 
are close to 0 beyond that distance.

For prediction locations with an empty neighbourhood or too far 
away from the observed values for computing accurate weights, 
predicted values are set to missing.

### Optional arguments

* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)
* verb : boolean -- verbose mode; if true, print the count of predicted values (default value is false)

### Examples

* Let us first define some initial arguments (ck,c,z) and (nmax,dmax,s):
```julia-repl
julia> ck=[0.5 0.5]; c=rand(10,2); z=randn(10); 
       dmax=0.5; nmax=5; s=1;
```

* To predict using all values up to radius dmax:
```julia-repl
julia> zk=kernelsmoothing(ck,c,z,dmax,Inf,s); display(zk);
```

* To predict using at most nmax closest values:
```julia-repl
julia> zk=kernelsmoothing(ck,c,z,Inf,nmax,s); display(zk);
```

* Note that the simple moving average prediction and the nearest neighbour prediction
  are limit cases when s tends to Inf and to 0, respectively (s=Inf and s=0 cannot
  be used here and an error is issued). See the `invdist()` function for these cases.

### Dates & authors

* Modified August 10, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function kernelsmoothing(ck,c,z,dmax,nmax,s;st=false,sc=missing,verb=false)

    ### Check for values of s

    if isinf(s)
        @error("kernelsmoothing : s=Inf is the nearest-neighbour method ; see the `invdist()` function.")
        return
    end

    if iszero(s)
        @error("kernelsmoothing : s=0 is the moving arithmetic average method ; see the `invdist()` function.")
        return
    end

    ### Do unit tests and get dimensions

    (c,z,_,_,_)=UT_czidx("kernelsmoothing",c,z,[],st)
    (ck,c,nk,_,_)=UT_c1c2("kernelsmoothing",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="kernelsmoothing")
        end

        c0=ck[i,:]                      # extract coordinates of ith location
        c0=reshape(c0,1,:)              # make sure this is 1 by ndim array (ndim not specified)
        (idx,d)=neighbours(c0,c,dmax,nmax;st,sc)  # select neighbourhood
        if !isempty(idx)                # there is at least one location in neighbourhood
            zidx=z[idx]                 # select corresponding values
            w=gausspdf.(d;m=0,v=s^2)    # calculate the weights
            w=w./sum(w);                # normalize the weights
            if !isnan(w[1])             # if normalized weights are not NaN's resulting from 0/0
                zk[i]=w'*zidx;          # compute the weighted average
            end
        end
    end

    return zk
end
