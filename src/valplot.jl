# Plots : valplot - plot values as texts for 2D coordinates

"""
    hnew=valplot(c,z;idx=missing,idxname=missing,h=missing,fmt="%3.3g",kwargsfont...)

Plot sample values as text at a set of 2D coordinates.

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
* fmt : string -- format for the number-to-string conversion (default value is "%3.3g")
* kwargsfont : named tuple -- optional keywords features for the text font (see below) (default value is [])

The default format for the number-to-string conversion is the more compact of either 
fixed-point or scientific notation, with 3 significant digits and a front spacing of 3 
for avoiding an overlay with the associated marker.

This function uses the default GR backend for the Plots package. The chosen default values 
for kwargsfont are : `halign=:left, valign=:center, color=:blue, pointsize=8`. See the `font` 
function for the list of possible features.

When there are several variables, text colors will be automatically selected from the following 
list (in that order) : `:blue, :orange, :green, :red, :purple, :brown, :pink, :gray, :olive, :cyan`.

### Examples

* Plot 20 random values at random 2D locations over the unit square :
```julia-repl
julia> c=rand(20,2); z=randn(20); 
       using Plots; h=valplot(c,z); display(h);
```

* Do the same with two colors for two sets of 10 values each :
```julia-repl
julia> u=Int.(ones(10)); idx=[u;2*u]; 
       h=valplot(c,z;idx); display(h);
```

* Do the same with a 45° text rotation :
```julia-repl
julia> h=valplot(c,z;idx,rotation=45); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 05, 2026
* Patrick Bogaert

"""
function valplot(c,z;idx=missing,idxname=missing,h=missing,fmt="%3.3g",kwargsfont...)

    ### Do unit tests and get dimensions

    (c,z,idx,n,ndim)=UT_czidx("valplot",c,z,idx,[])
    (_,idxname,_,_)=UT_idxidxname("valplot",idx,idxname)

    if ndim!==2
        @error("valplot : can only plot values for 2D coordinates.")
        return
    end

    if !ismissing(idx)
        nv=unique(idx)
        nvtot=length(nv)
        if nvtot>10
            @error("valplot : not enough distinct colors at hand ; reduce the number of variables.")
            return
        end
    end

    ### set default font arguments (user-modifiable)

    if isempty(kwargsfont)
        kwargsfont=Dict(:halign=>:left,:valign=>:center,:color=>:blue,:pointsize=>8)    # set final default values
    else
        kwargdefault=Dict(:halign=>:left,:valign=>:center,:color=>:blue,:pointsize=>8)  # set initial default values
        kwargsfont=[kwargsfont...]
        nk=length(kwargsfont)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsfont[i][1]=>kwargsfont[i][2])  # overwrite default values
        end
        kwargsfont=kwargdefault     # set final default values
    end

    ### set default scatter arguments (non modifiable) and list of text colors (up to 11 variables)

    kwargsscat=Dict(:marker=>:circle,:markersize=>2,:color=>:black)
    list=(:blue,:orange,:green,:red,:purple,:brown,:pink,:gray,:olive,:cyan)

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    ### Plot values

    if ismissing(h)
        hnew=plot()         # initialize new figure
    else
        hnew=deepcopy(h)    # copy figure h to figure hnew
    end

    #---- univariate case

    if ismissing(idx)
        scatter!(hnew,
            c[:,1],c[:,2];
            legend=false,   # default attribute before kwargsplot
            kwargsscat...
        )
        for i in 1:n
            string=" $(cfmt(fmt,z[i]))"
            plot!(hnew,
                annotations=(
                    c[i,1],c[i,2],
                    text(string;kwargsfont...)
                )
            )
        end

    #---- multivariate case

    else
        for i in 1:nvtot
            idxi=(idx.==nv[i])
            ci=c[idxi,:]
            zi=z[idxi]
            ni=length(zi)
            scatter!(hnew,
                ci[:,1],ci[:,2];
                legend=true,            # default attributes before kwargsplot
                label=idxname[nv[i]], 
                kwargsscat...,
                color=list[i],          # color attribute after kwargsplot
            )
            for j in 1:ni
                string=" $(cfmt(fmt,zi[j]))"
                plot!(hnew,
                    annotations=(
                        ci[j,1],ci[j,2],
                        text(string;kwargsfont...,color=list[i])
                    )
                )
            end
        end
    end

    ### Increase upper limit for x axis (avoid text chopping)

    range=xlims(hnew)[2]-xlims(hnew)[1]  # get the x axis range
    plot!(hnew,
        xlimits=(xlims(hnew)[1],xlims(hnew)[1]+1.1*range)   # set new range
    )
    
    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return hnew
end
