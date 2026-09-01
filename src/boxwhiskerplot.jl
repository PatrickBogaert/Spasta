# Plots : boxwhiskerplot - plot the classical box and whisker diagram

"""
    h=boxwhiskerplot(z;idx=missing,idxname=missing,kwargsplot...)

Draw the classical box and whisker diagram for one or several samples. 
    
Bottom and top borders of the box are the 1st and 3rd quartiles q1 and 
q3, respectively. Bottom and top whiskers are max(q1-1.5\\*iqr,min(z)) and 
min(q3+1.5\\*iqr,max(z)), respectively, where iqr=q3-q1. The bar in the box
is the median.

### Arguments and returns

* z : vector (n) -- sample values
* h : object -- handle to the plot for subsequent use

### Optional arguments

* idx : vector (n) -- positive integer values for indexing variables in z (default value is missing)
* idxname : vector (nn) -- strings with the names associated to the values in idx (default value is missing)
* kwargsplot : named tuple -- optional keywords attributes for the plots (see below) (default value is [])

The idxname argument is used to label the subplots. The name associated with 
idx[i] is idxname[idx[i]]. The maximum value in idx thus cannot exceed the 
length of idxname.

If needed, see the `noidx2idx()` function for converting pairs of (ci,zi) 
coordinates and values for distinct variables to single array of coordinates, 
vector of values and index.

This function uses the default GR backend for the Plots.jl package. The chosen 
default values for kwargsplot are : `marker=:circle, color=:blue, alpha=0.5`. 
Type `plotattr(:Series)` and `plotattr(:Plot)` for a list of existing attributes.

### Examples

*  Draw the box and whisker diagram for a random sample of 50 values:
```julia-repl 
julia> z=exp.(randn(50)); 
       using Plots; h=boxwhiskerplot(z); display(h);
```

* Do the same as if these are two samples of 25 values each:
```julia-repl 
julia> u=Int.(ones(25)); idx=[u;2*u]; 
       h=boxwhiskerplot(z;idx); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 13, 2026
* Patrick Bogaert

"""
function boxwhiskerplot(z;idx=missing,idxname=missing,h=missing,kwargsplot...)

    ### Do unit tests and get dimensions

    (_,z,idx,_,_)=UT_czidx("boxwhiskerplot",[],z,idx,[])
    (_,idxname,_,_)=UT_idxidxname("boxwhiskerplot",idx,idxname)

    if !ismissing(idx)
        flag=1
        nv=unique(idx)
        nvtot=length(nv)
    else
        flag=0
        nv=1
        nvtot=1
        idx=ones(size(z))
    end

    ### Get statistics for all samples

    out=datastats([],z;idx,verb=false)
    minmin=min(out.vec_min...)
    maxmax=max(out.vec_max...)
    q1=out.vec_q1
    q2=out.vec_q2
    q3=out.vec_q3
    iqr=q3-q1                       # interquartile range
    lw=max.(q1-1.5*iqr,out.vec_min) # lower whiskers
    uw=min.(q3+1.5*iqr,out.vec_max) # upper whiskers

    ### set default plot arguments (user-modifiable)

    if isempty(kwargsplot)
        kwargsplot=Dict(:marker=>:circle,:markersize=>5,:color=>:blue,:alpha=>0.5)    # set final default values
    else
        kwargdefault=Dict(:marker=>:circle,:markersize=>5,:color=>:blue,:alpha=>0.5)  # set initial default values
        kwargsplot=[kwargsplot...]
        nk=length(kwargsplot)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])  # overwrite default values
        end
        kwargsplot=kwargdefault     # set final default values
    end

    ### set default font and line arguments (non modifiable)

    kwargsfont=Dict(:halign=>:center,:valign=>:top,:color=>:black,:pointsize=>10) 
    kwargsline=Dict(:markersize=>0,:alpha=>1)

    ### Define function for drawing a rectangle

    rectangle(w,h,x,y) = Shape(x .+ [0,w,w,0], y .+ [0,0,h,h])     # example : plot!(rectangle(3,2,0,0), opacity=.5)

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    ### Plot the boxplots

    w=0.75      # set individual boxes width
    h=plot()
    plot!(h,
        xaxis=false,
        legend=false,
    )
    for i in 1:nvtot
        zi=z[idx.==nv[i]]                               # keep values for ith variable
        zi=zi[(zi.>uw[i]) .|| (zi.<lw[i])]              # restrict to those oustide the whiskers
        rect=rectangle(w,q3[i]-q1[i],i-w/2,q1[i])       # define the box size and position

        scatter!(h,ones(size(zi))*i,zi;kwargsplot...)   # draw values outside the whiskers
        plot!(h,rect;kwargsplot...,opacity=0.2)         # draw box
        plot!(h,[i-0.25;i+0.25],[q2[i],q2[i]];kwargsplot...,kwargsline...)
        plot!(h,[i-0.15;i+0.15],[lw[i];lw[i]];kwargsplot...,kwargsline...)
        plot!(h,[i-0.15;i+0.15],[uw[i];uw[i]];kwargsplot...,kwargsline...)
        plot!(h,[i;i],[uw[i];q3[i]];kwargsplot...,kwargsline...)
        plot!(h,[i;i],[lw[i];q1[i]];kwargsplot...,kwargsline...)
        if flag==1
            plot!(h,annotations=(i,minmin-(maxmax-minmin)/20,text(idxname[nv[i]];kwargsfont...)))    
        end
    end

    d0=0.6                          # minimum value for the ratio on figure width
    d=0.14                          # resizing factor
    (width,height)=h[:size]         # get figure width and height
    plot!(h,xlims=[0,nvtot+1])      # set limits for x axis
    plot!(h,xticks=(0:1:nvtot+1))   # set horizontal ticks at integer values
    plot!(h,size=[(d0+(nvtot-1)*d)*width,height])   # resize the figure according to nvtot

    ### Change backend to initial one

    backend(backend_init)

    ### Returns
    
    return h
end
