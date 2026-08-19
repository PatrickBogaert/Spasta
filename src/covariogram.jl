# Covariography : covariogram - method-of-moments covariogram estimation

""" 
    (d,co,o,h)=covariogram(c,z,cl;amin=missing,amax=missing,disp=false)

Method-of-moments covariogram estimation from a sample of a spatial 
random variable in any dimension. For regularly spaced values in 1D, 
see  the much faster `covariogram1D()` function. For large data sets, see 
the less demanding `cz2vaco()` function.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- samples values at locations c
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc+1) -- mean distances in the nc intervals (first value is 0)
* co : vector (nc+1) -- estimated covariogram values (first value is the sample variance)
* o : vector (nc+1) -- number of pairs in the nc intervals (first value is equal to n-1)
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

The sample variance estimate is represented on the covariogram drawing 
as a marker at a null distance.

### Examples

* Estimate a pure nugget effect covariogram over the unit square :

```julia-repl
julia> c=rand(100,2); z=randn(100); cl=collect(0:0.05:0.5); 
       (d,co,o)=covariogram(c,z,cl,disp=true); display([d co o]);
```

See also the `pairsplot2D()` function for some examples about the use of amin and amax.

### Dates & authors

* Modified April 23, 2026 -- Created March 04, 2026
* Patrick Bogaert

""" 
function covariogram(c,z,cl;amin=missing,amax=missing,disp=false)

    ### Do unit tests and get dimensions

    (c,z,_,n,ndim)=UT_czidx("covariogram",c,z,[],[])
    nc=length(cl)-1

    ### Check for inputs 

    if (!ismissing(amin) || !ismissing(amax)) && ndim!==2
        error("covariogram : angles can only be used for 2D coordinates.")
        return
    end
    
    ### Build index for pairs

    (idx1,idx2)=pairsindex(n)
    isOK=Vector{Bool}(undef,(Int(n*(n-1)/2)))
    fill!(isOK,true)

    ### Compute Euclidean distances and product differences

    dist=sqrt.(sum((c[idx1,:] .- c[idx2,:]).^2,dims=2))
    m=mean(z)
    prodz=(z[idx1].-m).*(z[idx2].-m)

    ### Compute angle if required

    if !ismissing(amin) && !ismissing(amax)

        if abs(amin)>90 || abs(amax)>90
            error("covariogram : angles are in degrees and must be in [-90°,90°]")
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
    co=Vector{Union{Float64,Missing}}(undef,nc)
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
        prodzi=prodz[isOKi]         # select appropriate values
        o[i]=Int(sum(isOKi))        # number of pairs for the interval

        if o[i]==0
            lb=cl[i]
            ub=cl[i+1]
            @warn("covariogram : there are no pairs in interval ($lb,$ub].")
            d[i]=missing           
            co[i]=missing
        else
            d[i]=mean(disti)        # mean distance for the interval
            co[i]=sum(prodzi)/o[i]  # value of the estimated variogram
        end

    end

    ### Add variance estimate (covariogram at null distance) as first value

    varz=var(z)
    pushfirst!(d,0)
    pushfirst!(co,varz)
    pushfirst!(o,n-1)

    ### Display result if requested
    
    if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=scatter(d[2:end],co[2:end],
            xlimits=(-0.05*max(cl...),1.1*max(cl...)),
            markercolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Covariogram",
            frame=:origin
        )
        plot!(h,d,co,linecolor=:blue)
        scatter!(h,[d[1]],[co[1]],markercolor=:red)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    if disp==true
        return d,co,o,h
    else
        return d,co,o
    end
end
