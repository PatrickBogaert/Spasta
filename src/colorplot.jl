# Plots : colorplot - plot values as gradient-colored symbols for 2D coordinates

""" 
    hnew=colorplot(c,z;idx=missing,idxname=missing,h=missing,kwargsplot...)

Plot sample values as colored symbols at a set of 2D coordinates using a 
continuous gradient color scheme.

No data transformation is done when the values are those for a single variable. 
When there are several variables, values are standardized by subtracting means 
and scaling to unit variances, so that the same color gradient can be used for 
all of them. 

If needed, see the `noidx2idx()` function for converting pairs of (ci,zi) 
coordinates and values for distinct variables to single array of coordinates, 
vector of values and index.

### Arguments and returns

* c : array (n,2) -- coordinates at n locations 
* z : vector (n) -- sample values at these locations
* hnew : object -- handle to the (new) plot for subsequent use

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* idxname : vector (nn) -- strings with the names associated to the values in idx (default value is missing)
* h : object -- handle to a previous plot if needed (default value is missing)
* kwargsplot : named tuple -- optional keywords attributes for the plots (see below) (default value is [])

This function uses the default GR backend for the Plots package. The chosen 
default values for kwargsplot are : `marker=:circle, markersize=8, color=:inferno, 
alpha=0.8`. Type `plotattr(:Series)` and `plotattr(:Plot)` for a list of existing 
attributes.

When there are several variables, marker shapes will be automatically selected 
from the following list (in that order) : `:circle, :rect, :utriangle, :dtriangle, 
:diamond, :star5, :pentagon, :cross, :xcross, :+, :x`.

### Examples

* Plot 50 random values at random 2D locations over the unit square :
```julia-repl
julia> c=rand(50,2); z=randn(50); 
       using Plots; h=colorplot(c,z); display(h);
```

* Do the same with two markers for two sets of 25 values each :
```julia-repl
julia> u=Int.(ones(25)); idx=[u;2*u]; 
       h=colorplot(c,z;idx); display(h);
```

* Do the same with another color gradient :
```julia-repl
julia> h=colorplot(c,z;idx,color=:jet); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 04, 2026
* Patrick Bogaert

""" 
function colorplot(c,z;idx=missing,idxname=missing,h=missing,kwargsplot...)

    ### Do unit tests and get dimensions

    (c,z,idx,_,ndim)=UT_czidx("colorplot",c,z,idx,[])
    (_,idxname,_,_)=UT_idxidxname("colorplot",idx,idxname)

    if ndim!==2
        @error("colorplot : can only plot values for 2D coordinates.")
        return
    end

    if !ismissing(idx)
        nv=unique(idx)
        nvtot=length(nv)
        if nvtot>11
            @error("colorplot : not enough distinct markers at hand ; reduce the number of variables.")
            return
        end
    end

    ### set default marker arguments (user-modifiable)

    if isempty(kwargsplot)
        kwargsplot=Dict(:marker=>:circle,:markersize=>8,:color=>:inferno,:alpha=>0.8)     # set final default values
    else
        kwargdefault=Dict(:marker=>:circle,:markersize=>8,:color=>:inferno,:alpha=>0.8)   # set initial default values
        kwargsplot=[kwargsplot...]
        nk=length(kwargsplot)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])      # overwrite default values
        end
        kwargsplot=kwargdefault                                         # set final default values
    end

    ### Define list of marker shapes (up to 11 variables)

    list=(:circle,:rect,:utriangle,:dtriangle,:diamond,
            :star5,:pentagon,:cross,:xcross,:+,:x)

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)  
    
    ### Plot values

    if ismissing(h)
        hnew=plot()         # initialize new figure
    else
        hnew=deepcopy(h)    # get input figure
    end

    #---- Univariate case

    if ismissing(idx)
        scatter!(hnew,
            c[:,1],c[:,2];
            marker_z=z,
            colorbar=true,           # default attributes before kwargsplot
            legend=false,
            kwargsplot... 
        )

    #---- Multivariate case

    else
        for i in 1:nvtot
            idxi=(idx.==nv[i])
            ci=c[idxi,:]
            zi=z[idxi]
            zi=(zi.-mean(zi))/std(zi)
            scatter!(hnew,
               ci[:,1],ci[:,2]; 
               marker_z=zi,
               colorbar=true,           # default attributes before kwargsplot
               legend=true,
               label=idxname[nv[i]],
               kwargsplot...,  
               marker=list[i]           # marker color attribute after kwargsplot
            )
        end
    end

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return hnew
end
