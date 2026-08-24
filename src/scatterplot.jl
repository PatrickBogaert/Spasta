# Plots : scatterplot - plot histograms and scatter plots for several variables

"""
    h=scatterplot(c,z,idx;idxname=missing,kwargsplot...)

Plot a matrix of subplots for a set of samples from different variables, 
where diagonal suplots are the histograms for each sample and off-diagonal
subplots are the scatter plots for each pair of variables by using their 
collocated values only.

All coordinates and values need to be provided as a single array and vector
whatever the number of variables. See the `noidx2idx()` function for merging 
coordinates and values of several variables as a single set of coordinates, 
values and index.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- sample values for the variables at these locations
* idx : vector(n) -- positive integer values for indexing variables in z
* h : object -- handle to the plot for subsequent use

### Optional arguments

* idxname : vector (nn) -- strings with the names associated to the values in idx (default value is missing)
* kwargsplot : named tuple -- optional keywords attributes for the plots (see below) (default value is [])

This function uses the default GR backend for the Plots package. The chosen 
default values for kwargsplot are : `marker=:circle, color=:blue, alpha=0.5`. 
Type `plotattr(:Series)` and `plotattr(:Plot)` for a list of existing attributes.

### Examples

* Let us first define two sets of 50 and 150 coordinates each in 2D :
```julia-repl 
julia> c_coll1=rand(50,2); c_coll2=rand(150,2);
```

* Let us build fictitious c,z,idx for 3 variables with (c\\_coll1,c\\_coll2) included in c :
```julia-repl 
julia> c1=[c_coll1;rand(150,2)]; c2=[c_coll2;rand(50,2)]; c3=[c_coll1;c_coll2]; c=[c1;c2;c3];
       z=randn(600); u=Int.(ones(200)); idx=[u;2*u;3*u];
```

* We can now draw the corresponding histograms and scatter plots (there is nothing for pair 1-2)
```julia-repl 
julia> using Plots; h=scatterplot(c,z,idx); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 05, 2026
* Patrick Bogaert

"""
function scatterplot(c,z,idx;idxname=missing,kwargsplot...)

    ### Do unit tests and get dimensions

    (c,z,idx,_,_)=UT_czidx("scatterplot",c,z,idx,[])
    (_,idxname,_,_)=UT_idxidxname("scatterplot",idx,idxname)

    nv=unique(idx)
    nvtot=length(nv)
    if nvtot==1
        @error("scatterplot : values for at least two variables are needed.")
        return
    end

    ### set default scatter and histograms arguments (user-modifiable)

    if isempty(kwargsplot)
        kwargsplot=Dict(:marker=>:circle,:color=>:blue,:alpha=>0.5)      # set final default values
    else
        kwargdefault=Dict(:marker=>:circle,:markersize=>5,:color=>:blue,:alpha=>0.5)    # set initial default values
        kwargsplot=[kwargsplot...]
        nk=length(kwargsplot)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])  # overwrite default values
        end
        kwargsplot=kwargdefault     # set final default values
    end

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)     

    ### Initialize figure

    h=plot(layout=(nvtot,nvtot))    # open blank figure
    (width,height)=h[:size]         # get size values
    k=0.75                          # scaling factor
    plot!(h,size=(k*nvtot*width,k*nvtot*height))  # multiply size by number of variables

    ### Double loop over the variables

    count=0
    for i in 1:nvtot
        for j in 1:nvtot
            count=count+1

            #---- Display histograms on diagonal

            if i==j
                zi=z[idx.==nv[i]]
                histogram!(h,subplot=count,
                    zi;
                    legend=false,           # default attributes before kwargsplot
                    xlabel=idxname[nv[i]],
                    kwargsplot...,
                )
                if i==nvtot
                    plot!(h,subplot=count,bottom_margin=2mm*nvtot)
                end
            end

            #---- Display scatter plots above diagonal

            if i<j 
                ci=c[idx.==nv[i],:]
                cj=c[idx.==nv[j],:]
                zi=z[idx.==nv[i]]
                zj=z[idx.==nv[j]]
                (idx1,idx2)=duplicate(ci,cj)
                zi=zi[idx1]
                zj=zj[idx2]
                scatter!(h,subplot=count,
                    zj,zi;
                    legend=false,       # default attributes before kwargsplot
                    kwargsplot...,
                )
            end

            #--- display nothing on sub-diagonal subplots

            if i>j
                plot!(h,subplot=count,legend=false,grid=false,foreground_color_subplot=:white)
            end

        end
    end

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return h
end