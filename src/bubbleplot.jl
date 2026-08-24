# Plots : bubbleplot - plot values as circles of various for 2D coordinates

""" 
    hnew=bubbleplot(c,z;idx=missing,idxname=missing,h=missing,maxsize=20,kwargsplot...)

Plot sample values as circles at a set of 2D coordinates, where the surface 
of the circle is proportional to the value.

When there are several variables, values are standardized by subtracting means 
and scaling to unit variances, so that the same scale for the circles is used
for all of them. 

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
* maxksize : scalar -- maximum size of the markers (default value is 20)
* kwargsplot : named tuple -- optional keywords attributes for the plots (see below) (default value is [])

This function uses the default GR backend for the Plots package. The chosen 
default values for kwargsplot are : `marker=:circle, color=:blue, alpha=0.5`. 
Type `plotattr(:Series)` and `plotattr(:Plot)` for a list of existing attributes.

When there are several variables, bubble colors will be automatically selected 
from the following list (in that order) : `:blue, :orange, :green, :red, :purple, 
:brown, :pink, :gray, :olive, :cyan`.

### Examples

* Plot 50 random values at random 2D locations over the unit square :
```julia-repl
julia> c=rand(50,2); z=randn(50); 
       using Plots; h=bubbleplot(c,z); display(h);
```

* Do the same with two colors for two sets of 25 values each :
```julia-repl
julia> u=Int.(ones(25)); idx=[u;2*u]; 
       h=bubbleplot(c,z;idx); display(h);
```

* Do the same with bigger bubbles :
```julia-repl
julia> h=bubbleplot(c,z;idx,maxsize=40); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 05, 2026
* Patrick Bogaert

""" 
function bubbleplot(c,z;idx=missing,idxname=missing,h=missing,maxsize=20,kwargsplot...)

    ### Do unit tests and get dimensions

    (c,z,idx,_,ndim)=UT_czidx("bubbleplot",c,z,idx,[])
    (_,idxname,_,_)=UT_idxidxname("bubbleplot",idx,idxname)

    if ndim!==2
        @error("bubbleplot : can only plot values for 2D coordinates.")
        return
    end

    if !ismissing(idx)
        nv=unique(idx)
        nvtot=length(nv)
        if nvtot>10
            @error("bubbleplot : not enough distinct colors at hand ; reduce the number of variables.")
            return
        end
    end

    ### Define circle parameters and interpolation function

    if maxsize<=3
        @error("bubbleplot : maxsize is too low ; choose a value >> 3.")
        return
    end

    ### set default scatter arguments (user-modifiable)

    if isempty(kwargsplot)
        kwargsplot=Dict(:marker=>:circle,:color=>:blue,:alpha=>0.5)     # set final default values
    else
        kwargdefault=Dict(:marker=>:circle,:color=>:blue,:alpha=>0.5)   # set initial default values
        kwargsplot=[kwargsplot...]
        nk=length(kwargsplot)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])      # overwrite default values
        end
        kwargsplot=kwargdefault                                         # set final default values
    end

    ### Define list of marker colors (up to 11 variables)

    list=(:blue,:orange,:green,:red,:purple,:brown,:pink,:gray,:olive,:cyan)

    ### Internal functions for mapping radius <-> surfaces

    function equiradii(z,maxsize)   # internal functions for mapping to surfaces

        rmin=3          # minimum radius for min(z...)
        rmax=maxsize    # maximum radius for max(z...)
        smin=pi*rmin^2  # equivalent minimum surface
        smax=pi*rmax^2  # equivalent maximum surface

        zmin=min(z...)
        zmax=max(z...)
        s=(z.-zmin)/(zmax-zmin) # linear mapping from [zmin,zmax] to [0,1]
        s=s*(smax-smin).+smin   # linear mapping from [0,1] to [smin,smax]
        r=sqrt.(s/pi)           # equivalent radii in [rmin,rmax]

        return r
    end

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
            legend=false,   # default attributes before kwargsplot
            kwargsplot...,
            markersize=equiradii(z,maxsize),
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
                legend=true,            # default attributes before kwargsplot
                label=idxname[nv[i]],
                kwargsplot...,
                markersize=equiradii(z,maxsize),
                color=list[i],          # color attribute after kwargsplot
            )
        end
    end

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return hnew
end
