# Covariography : variogram - method-of-moments variogram estimation

""" 
    (d,va,o,h)=variogram(c,z,cl;amin=missing,amax=missing,disp=false)

Method-of-moments variogram estimation from a sample of a spatial 
random variable in any dimension. For regularly spaced values in 1D, 
see the much faster `variogram1D()` function. For large data sets, see 
the less demanding `cz2vaco()` function.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- samples values at locations c
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc) -- mean distances in the nc intervals
* va : vector (nc) -- estimated variogram values
* o : vector (nc) -- number of pairs in the nc intervals
* h : object -- handle to the plot for subsequent use (only if disp=true)

For the pairs selection, each distance interval is open on the 
left and closed on the right, i.e. with (cl[i],cl[i+1]] for 
the ith interval.

### Optional arguments

* amin : scalar -- minimum angle (in degrees) for the pairs of points (default value is missing)
* amax : scalar -- maximum angle (in degrees) for the pairs of points (default value is missing)
* disp : boolean -- true for drawing the estimated variogram (default value is false)

Angles can only be used for 2D coordinates. For the pairs selection, the angle interval 
is open on the left and closed on the right, i.e. (amin,amax], with amin,amax in [-90°,90°].
Angles are counted counterclockwise from the horizontal axis. Two cases 
are handled for the angle a :

* if amin<amax, pairs that are selected are those for which a>amin and a<=amax
* if amin>amax, pairs that are selected are those for which a>amin or a<=amax

The sample variance estimate is represented on the variogram drawing as an 
horizontal dashed line.

### Examples

* Estimate a pure nugget effect variogram over the unit square :

```julia-repl
julia> c=rand(100,2); z=randn(100); cl=collect(0:0.05:0.5); 
       (d,va,o)=variogram(c,z,cl,disp=true); display([d va o]);
```

See also the `pairsplot2D` function for some examples about the use of amin and amax.

### Dates & authors

* Modified April 23, 2026 -- Created March 02, 2026
* Patrick Bogaert

""" 
function variogram(c,z,cl;amin=missing,amax=missing,disp=false)

    ### Do unit tests and get dimensions

    (c,z,_,n,ndim)=UT_czidx("variogram",c,z,[],[])
    nc=length(cl)-1

    ### Check for inputs 

    if (!ismissing(amin) || !ismissing(amax)) && ndim!==2
        @error("variogram : angles can only be used for 2D coordinates.")
        return
    end
    
    ### Build index for pairs

    (idx1,idx2)=pairsindex(n)
    isOK=Vector{Bool}(undef,(Int(n*(n-1)/2)))
    fill!(isOK,true)

    ### Compute Euclidean distances and squared differences

    dist=sqrt.(sum((c[idx1,:] .- c[idx2,:]).^2,dims=2))
    dz2=(z[idx1]-z[idx2]).^2

    ### Compute angle if required

    if !ismissing(amin) && !ismissing(amax)

        if abs(amin)>90 || abs(amax)>90
            @error("variogram : angles are in degrees and must be in [-90°,90°].")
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

    ### Loop of the distance intervals (and possibly angle interval)

    d=Vector{Union{Float64,Missing}}(undef,nc)
    va=Vector{Union{Float64,Missing}}(undef,nc)
    o=Vector{Union{Int64,Missing}}(undef,nc)

    for i in 1:nc  # Loop over distance intervals

        isOKi=copy(isOK)            # make a new copy for each interval
        idx1i=copy(idx1)           
        idx2i=copy(idx2)  

        isOKi[dist.<=cl[i]].=0      # throw away too small distances
        isOKi[dist.>cl[i+1]].=0     # throw away too big distances
    
        idx1i=idx1i[isOKi]          # update the index
        idx2i=idx2i[isOKi]
        disti=dist[isOKi]           # select appropriate distances
        dz2i=dz2[isOKi]             # select appropriate values

        o[i]=Int(sum(isOKi))        # number of pairs for the interval
        if o[i]==0
            lb=cl[i]
            ub=cl[i+1]
            @warn("variogram : there are no pairs in interval ($lb,$ub].")
            d[i]=missing           
            va[i]=missing
        else
            d[i]=mean(disti)         # mean distance for the interval
            va[i]=sum(dz2i)/(2*o[i]) # value of the estimated variogram
        end

    end

    ### Display result if requested

    if disp==true

        varz=var(z)
        
        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=plot(d,va,
            xlimits=(-0.01*max(cl...),1.1*max(cl...)),
            ylimits=(-0.01*varz,1.1*max(va...,varz)),
            linecolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Variogram",
            frame=:origin
        )
        plot!(h,[0;max(cl...)],[varz;varz],linestyle=:dash,linecolor=:teal)
        scatter!(h,d,va,markercolor=:blue)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    ### Returns

    if disp==true
        return d,va,o,h
    else
        return d,va,o
    end
end
