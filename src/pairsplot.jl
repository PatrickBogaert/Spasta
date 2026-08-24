# Plots : pairsplot - plot pairs of points for intervals of distance and angle in 2D

""" 
    (idx1,idx2,h)=pairsplot(c,dmin,dmax;amin=missing,amax=missing,kwargsplot...)

Plot the pairs of points separated by an Euclidean distance (and 
possibly with an angle) that belongs to a specified interval, and 
return the indexes of the corresponding pairs of coordinates.
Only 2D coordinates can be used.

### Arguments and returns

* c : array(n,2) -- coordinates at n locations in 2D
* dmin : scalar -- minimum distance separating pairs of points
* dmax : scalar -- maximum distance separating pairs of points
* idx1 : vector (k) -- positive integer values for the first index
* idx2 : vector (k) -- positive integer values for the second index
* h : object -- handle to the plot for subsequent use

For the pairs selection, the distance interval is open on 
the left and closed on the right, i.e. (dmin,dmax].

Each (idx1[i],idx2[i]) identifies the positions of the coordinates
in c that corresponds to one of the pair.

### Optional arguments

* amin : scalar -- minimum angle (in degrees) for the pairs of points (default value is missing)
* amax : scalar -- maximum angle (in degrees) for the pairs of points (default value is missing)
* kwargsplot : named tuple -- optional keywords attributes for the plot (default value is [])

This function uses the default GR backend for the Plots package. Type `plotattr(:Plot)` 
for a list of existing attributes.

For the pairs selection, the angle interval is open on the left 
and closed on the right, i.e. (amin,amax], with amin,amax in [-90°,90°].
Angles are counted counterclockwise from the horizontal axis. Two cases 
are handled for the angle a :

* if amin<amax, pairs that are selected are those for which a>amin and a<=amax
* if amin>amax, pairs that are selected are those for which a>amin or a<=amax

### Examples

* Let us first define a random set of 2D coordinates over the unit square :

```julia-repl
julia> c=rand(50,2); 
       using Plots; h=scatter(c[:,1],c[:,2], label=false); display(h);
```

* Select all possible pairs of points whatever the distance :

```julia-repl
julia> dmin=0; dmax=Inf; 
       (idx1,idx2,h)=pairsplot(c,dmin,dmax); display(h);
```

* Select all pairs with an angle of ± 20° around the horizontal axis :

```julia-repl
julia> dmin=0; dmax=Inf; amin=-20; amax=20; 
       (idx1,idx2,h)=pairsplot(c,dmin,dmax;amin,amax); display(h);
```

* Select all pairs with an angle of ± 20° around the vertical axis :

```julia-repl
julia> dmin=0; dmax=Inf; amin=70; amax=-70; 
       (idx1,idx2,h)=pairsplot(c,dmin,dmax;amin,amax); display(h);
```

* Same as above but only for distances in (0,0.25] :

```julia-repl
julia> dmin=0; dmax=0.25; amin=70; amax=-70; 
       (idx1,idx2,h)=pairsplot(c,dmin,dmax;amin,amax); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created March 01, 2026
* Patrick Bogaert

""" 
function pairsplot(c,dmin,dmax;amin=missing,amax=missing,kwargsplot...)

    ### Do unit tests and get dimensions

    (c,n,ndim)=UT_c("pairsplot",c,[])

    if ndim!==2
        @error("pairsplot : only 2D coordinates can be used.")
        return
    end

    ### Build index for pairs

    (idx1,idx2)=pairsindex(n)
    isOK=Vector{Bool}(undef,(Int(n*(n-1)/2)))
    fill!(isOK,true)

    ### Compute Euclidean distances and update index

    dist=sqrt.(sum((c[idx1,:] .- c[idx2,:]).^2,dims=2))
    
    isOK[dist.<=dmin].=0
    isOK[dist.>dmax].=0

    ### If needed, compute angle (in degrees) and update index

    if !ismissing(amin) && !ismissing(amax)

        if abs(amin)>90 || abs(amax)>90
            @error("pairsplot : angles are in degrees and must be in [-90°,90°].")
            return
        end

        dc=[c[idx1,1]-c[idx2,1]  c[idx1,2]-c[idx2,2]]
        tana=(dc[:,2]./dc[:,1])
        a=atand.(tana)

        if amin<=amax
            isOK[a.<=amin .|| a.>amax].=0
        else
            isOK[a.<=amin .&& a.>amax].=0
        end
    end

    ### Select appropriate pairs

    idx1=idx1[isOK]
    idx2=idx2[isOK]
    dist=dist[isOK]
    nOK=sum(isOK)

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    ### Plot pairs

    h=plot(;kwargsplot...)
    if nOK==0
        @warn("pairsplot : no pairs of points exist for these distance and angle intervals.")
        scatter!(h,
            c[:,1],c[:,2],
            legend=false,
        )
    else
        for i in 1:nOK
            plot!(h,
                [c[idx1[i],1];c[idx2[i],1]],[c[idx1[i],2];c[idx2[i],2]],
                linecolor=:blue,
                legend=false
            )
        end
        scatter!(h,
            c[:,1],c[:,2],
            legend=false,
            marker=:circle,
            markersize=4,
            markercolor=:red
        )
    end

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return idx1,idx2,h
end
