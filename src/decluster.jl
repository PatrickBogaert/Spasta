# Geometry : decluster - declustering weights based on spatial density

""" 
    w=decluster(c,nc;st=false,sc=missing)

Declustering weights for values based on their spatial density, where 
weights are proportional to the mean Euclidean distance to the nc closest 
surrounding locations.

### Arguments and returns

* c :  array (n,ndim) -- coordinates at n locations
* nc : scalar -- number of closest locations to be considered
* w : vector (n) -- weights, with sum(w)=1

### Optional arguments

* st : boolean -- if true, first ndim-1 columns of ck and c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)

### Examples

* Using weights based on the mean distance to the 2 closest locations in 2D:
```julia-repl
julia> c=rand(10,2); w=decluster(c,2); 
       using Plots; h=valplot(c,w); display(h);
```

### Dates & authors

* Modified April 22, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function decluster(c,nc;st=false,sc=missing)

    ### Do unit test and get dimensions

    (c,n,_)=UT_c("decluster",c,[])

    if n<=nc
        @error("decluster : number of locations must exceed number of closest ones.")
        return
    end

    ### Compute weights

    w=Vector{Float64}(undef,n)

    for i in 1:n
        c0=c[i,:]
        c0=reshape(c0,1,:)      # make sure this is 1 by ndim array (ndim not specified)
        ctemp=c[1:end .!==i,:]  # delete ith line
        (_,d)=neighbours(c0,ctemp,Inf,nc;st,sc) # keep nc closest locations
        w[i]=sum(d)             # compute sum of distances (faster than mean distance)
    end
    w=w./sum(w)                 # normalize the vector of weights that must sum to one

    return w
end
