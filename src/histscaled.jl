# Stats : histscaled - density-scaled histogram

"""
    (cl,fr,h)=histscaled(z;w=missing,disp=false,kwargsplot...)

Compute the density-scaled histogram (i.e., unit area histogram) from a
sample by binning values into nc intervals. 

The number of intervals is given by the oversmoothed (or Rice's) rule, with 
nc=ceil((2*n)^(1/3)), where n is the sample size. See [1] for more information.

Each interval is open on the left and closed on the right, i.e. with a bin defined 
as (cl[i],cl[i+1]] for the ith interval. The lowest and highest bounds cl[1] and
cl[nc+1] are equal to min(z...)-0.025\\*range and max(z...)+0.025\\*range, 
respectively, where range=max(z...)-min(z...).

### Arguments and returns

* z : vector (n) -- sample values
* cl : vector (nc+1) -- bounds for the nc bins (all bins have same width)
* fr : vector (nc) -- average frequency in the bins
* h : object -- handle to the plot for subsequent use (only if disp=true)

### Optional arguments

* w : vector (n) -- weights if needed (default value is missing)
* disp : boolean -- true for displaying the histogram (default value is false)
* kwargsplot : named tuple -- list of optional attributes for the plots (see below) (default value is [])

Typical weights are those coming from a spatial/space-time declustering
procedure. See, e.g., the `decluster()` function. If no weights are specified, 
they are chosen as equal for all values.

This function uses the default GR backend for the Plots package. The chosen 
default values for kwargsplot are : `color=:blue, alpha=0.5`. 
Type `plotattr(:Series)`, `plotattr(:Plot)` and `? bar` for a list of attributes.

### Examples

* Estimate and draw the density-scaled histogram of a random sample:
```julia-repl 
julia> z=randn(1000); (cl,fr)=histscaled(z;disp=true);
```

* Use the `bar()` function for drawing the histogram:
```julia-repl 
julia> h=bar((cl[1:end-1]+cl[2:end])/2,fr);
       using Plots; display(h);
```

### References

* [1] Terrell, G.R. and Scott, D.W. Oversmoothed nonparametric density estimates. 
  Journal of the American Statistical Association, Vol. 80, No. 389, pp. 209-214, 1985.

### Dates & authors

* Modified April 06, 2026 -- Created April 05, 2026
* Patrick Bogaert

"""
function histscaled(z;w=missing,disp=false,kwargsplot...)

    ### Do unit tests and get dimensions

    (z,n)=UT_z("histscaled",z)

    ### Set weights

    if ismissing(w)
        w=ones(n)/n     # set equal weights by default
    else
        nw=length(w)
        if nw!==n
            @error("histscaled : vector of values and weights must have same length.")
            return
        else 
            w=w/sum(w)  # make sure weights sum to one
        end
    end

    ### Get nc from Rice's rule and define intervals

    nc=Int(ceil((2*n)^(1/3)))   # ideal number of intervals
    zmin=min(z...)
    zmax=max(z...)
    range=zmax-zmin
    cl_first=zmin-0.025*range   # tolerance of 2.5% of range on the left
    cl_last=zmax+0.025*range    # tolerance of 2.5% of range on the right
    cl_range=cl_last-cl_first
    cl=(collect(0:nc)/nc)*cl_range.+cl_first # intervals covering range with 5% excess

    ### Bin values and get counts

   fr=zeros(nc+1)
    cl=sort(cl)             # make sure cl values are sorted

    for i in 1:n
        idx=sum(z[i].>cl)   # index of the right interval
        fr[idx]+=w[i]
    end

    fr=fr[1:nc]             # delete last extra interval
    A=sum(fr.*diff(cl))     # current area of the histogram
    fr=fr/A                 # now area is equal to 1

    ### Display result if requested

    if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        if isempty(kwargsplot)
            kwargsplot=Dict(:color=>:blue,:alpha=>0.5)     # set final default values
        else
            kwargdefault=Dict(:color=>:blue,:alpha=>0.5)   # set initial default values
            kwargsplot=[kwargsplot...]
            nk=length(kwargsplot)                   
            for i in 1:nk                                                   
                push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])      # overwrite default values
            end
            kwargsplot=kwargdefault                                         # set final default values
        end


        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=plot()
        bar!(h,(cl[1:end-1]+cl[2:end])/2,fr;legend=false,kwargsplot...)

        display(h)
        backend(backend_init)       # change backend to initial one
    end

    ### Returns

    if disp==true
        return cl,fr,h
    else
        return cl,fr
    end

end