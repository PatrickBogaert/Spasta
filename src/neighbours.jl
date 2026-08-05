# Geometry : neighbours - spatial neighbourhood of a location 

""" 
    (idx,d)=neighbours(c0,c,dmax,nmax;st=false,sc=missing)

Index and distance vectors for the locations in array c that are in the 
spatial/space-time neighbourhood of a location c0 using an Euclidean metric, 
by keeping at most the nmax closest locations with distances that do not 
exceed dmax.

### Arguments and returns

* c0 : array (1,ndim) -- spatial/space-time coordinates (at 1 location/time instant)
* c :  array (n,ndim) -- spatial/space-time coordinates (at n locations/time instants)
* dmax : scalar -- maximum distance to consider for the neighbourhood
* nmax : scalar -- maximum number of closest locations to consider
* idx : vector (k) -- sorted indexes, so that c[idx,:] is the required neightbourhood
* d : vector (k) -- corresponding distances

### Optional arguments

* st : boolean -- if true, first ndim-1 columns of c0, c are spatial coordinates 
       while last column are time instants (default value is false)
* sc : scalar -- scaling factor used when st=true, so that space-time distance is 
       now d=ds+sc*dt, with ds the spatial Euclidean distance, dt the time increment, 
       and d<=dmax to be fulfilled (default value is missing)

### Examples

* Let us first define some spatial/space-time coordinates c0 and c :
```julia-repl
julia> c0=[0 0]; c=[1 0; 2 0 ; 2 1];
```

 * When considering spatial coordinates with at most 2 closest locations with distances <=1 : 
 ```julia-repl
julia> (idx,d)=neighbours(c0,c,1,2); display(idx); display(d);
1-element Vector{Int64}:
 1
1-element Vector{Float64}:
 1.0
```

* When considering spatial coordinates with 2 closest locations whatever the distances :
 ```julia-repl
julia> (idx,d)=neighbours(c0,c,Inf,2); display(idx); display(d);
2-element Vector{Int64}:
 1
 2
2-element Vector{Float64}:
 1.0
 2.0
```

* When considering space-time coordinates with all locations and a scaling factor sc=2 :
```julia-repl
julia> (idx,d)=neighbours(c0,c,Inf,Inf;st=true,sc=2); display(idx); display(d);
3-element Vector{Int64}:
 1
 2
 3
3-element Vector{Float64}:
 1.0
 2.0
 4.0
```

### Dates & authors

* Modified April 13, 2026 -- Created February 09, 2026
* Patrick Bogaert

""" 
function neighbours(c0,c,dmax,nmax;st=false,sc=missing)

    ### Check for input validity

    if st==true && ismissing(sc)
        @error("neighbours : st=true but value for sc is missing.")
        return
    end

    ### Get dimensions of inputs

    n=size(c,1)  

    ### Build index of approriate locations

    if st==true                     # if space-time data
       (ds,dt)=coord2dist(c0,c;st)      # compute spatial distances and time increments
       d=ds+sc*dt                       # assemble in single metric using scaling factor
    else                            # if not space-time data
       d=coord2dist(c0,c)               # compute spatial distances
    end

    d=vec(d)               # convert Array to Vector
    idx=collect(1:n)       # build Vector of values from 1 to n
    idx=idx[d.<=dmax]      # keep only index where d<dmax
    if length(idx)>nmax    # if there are more than nmax locations
       v=sortperm(d[idx])  # find the position of sorted distances
       v=v[1:nmax]         # keep the first nmax elements
       idx=idx[v]          # keep only index of nmax closest locations
    end
    
    sort!(idx)             # sort the final index
    d=d[idx]               # extract the corresponding distances
    
    return idx,d
end
