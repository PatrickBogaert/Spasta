# Prediction : nearestneigh - predict using the nearest-neighbour method

""" 
    zk=nearestneigh(ck,c,z,st=false,sc=missing,verb=false)

Nearest-neighbour prediction at a set of locations by using the closest
value as predicted value.

### Arguments and returns

* ck : array (nk,ndim) -- coordinates of the prediction locations
* c : array (n,ndim) -- coordinates of the known values
* z : vector (n) -- known values at the c locations
* zk : vector (nk) -- predicted values at ck locations 

### Optional arguments
     
* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance and dt the time increment. 
       (default value is missing)
* verb : boolean -- verbose mode; if true, print the count of predicted values (default value is false)

### Examples

* Let us first define some initial arguments (ck,c,z):
```julia-repl
julia> ck=[0.5 0.5]; c=rand(10,2); z=randn(10);
```
 
* To do spatial predictions with 2D spatial coordinates:
```julia-repl
julia> zk=nearestneigh(ck,c,z); display(zk);
```

* To do space-time predictions with 1D spatial coordinates and sc=1:
```julia-repl
julia> zk=nearestneigh(ck,c,z;st=true,sc=1); display(zk);
```

### Dates & authors

* Modified August 10, 2026 -- Created July 07, 2026
* Patrick Bogaert

""" 
function nearestneigh(ck,c,z;st=false,sc=missing,verb=false)

    ### Do unit tests and get dimensions

    (c,z,_,_,_)=UT_czidx("nearestneigh",c,z,[],st)
    (ck,c,nk,_,_)=UT_c1c2("nearestneigh",ck,c,st)
    zk=Vector{Union{Float64,Missing}}(missing,nk)

    ### Loop over prediction locations

    for i in 1:nk

        if verb==true 
            printcount(i,nk;msg="nearestneigh")
        end

        c0=ck[i,:]          # extract coordinates of ith location
        c0=reshape(c0,1,:)  # make sure this is 1 by ndim array (ndim not specified)

        if st==true
            (ds,dt)=coord2dist(c,c0;st) # use the space-time metric
            d=ds .+ sc*dt
        else
            d=coord2dist(c,c0)          # use the Euclidean distance
        end

        d=vec(d)            # convert d to a Vector
        dmin=min(d...)      # get minimum distance
        idx=(d.==dmin)      # find all locations at that distance    
        zk[i]=mean(z[idx])  # average their values
    end

    return zk
end

