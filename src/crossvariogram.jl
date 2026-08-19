# Covariography : crossvariogram - method-of-moments cross-variogram estimation

""" 
    (d,va,o,h)=crossvariogram(c,z1,z2,cl;amin=missing,amax=missing,disp=false)

Method-of-moments cross-variogram estimation from the samples of two spatial 
random variables in any dimension. For regularly spaced values in 1D, see 
the much faster `crossvariogram1D()` function.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z1 : vector (n) -- sample values for the 1st variable
* z2 : vector (n) -- sample values for the 2nd variable
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc) -- mean distances in the nc intervals
* va : vector (nc) -- estimated cross-variogram values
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

The sample covariance estimate is represented on the cross-variogram drawing as an 
horizontal dashed line.

### Examples

* Estimate a pure nugget effect cross-variogram over the unit square :

```julia-repl
julia> c=rand(100,2); z1=randn(100); z2=randn(100); cl=collect(0:0.05:0.5); 
       (d,va,o)=crossvariogram(c,z1,z2,cl;disp=true); display([d va o]);
```

See also the `pairsplot2D()` function for some examples about the use of amin and amax.

### Dates & authors

* Modified April 23, 2026 -- Created March 04, 2026
* Patrick Bogaert

""" 
function crossvariogram(c,z1,z2,cl;amin=missing,amax=missing,disp=false)

    ### Do unit tests and get dimensions

    (z1,n1)=UT_z("crossvariogram",z1)
    (z2,n2)=UT_z("crossvariogram",z2)
    if n1!==n2
        @error("crossvariogram : z1 and z2 must have the same length.")
        return
    else
        n=n1
    end

    (c,_,_,_,ndim)=UT_czidx("crossvariogram",c,z1,[],[])    # check if c and z1 have same length and get ndim
    nc=length(cl)-1

    ### Check for inputs

    if (!ismissing(amin) || !ismissing(amax)) && ndim!==2
        @error("crossvariogram : angles can only be used for 2D coordinates.")
        return
    end
    
    ### Build index for pairs

    (idx1,idx2)=pairsindex(n)
    isOK=Vector{Bool}(undef,(Int(n*(n-1)/2)))
    fill!(isOK,true)

    ### Compute Euclidean distances and product of differences

    dist=sqrt.(sum((c[idx1,:] .- c[idx2,:]).^2,dims=2))
    proddz=(z1[idx1]-z1[idx2]).*(z2[idx1]-z2[idx2])

    ### Compute angle if required

    if !ismissing(amin) && !ismissing(amax)

        if abs(amin)>90 || abs(amax)>90
            @error("crossvariogram : angles are in degrees and must be in [-90°,90°].")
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
        proddzi=proddz[isOKi]       # select appropriate values

        o[i]=Int(sum(isOKi))        # number of pairs for the interval
        if o[i]==0
            lb=cl[i]
            ub=cl[i+1]
            @warn("crossvariogram : there are no pairs in interval ($lb,$ub].")
            d[i]=missing           
            va[i]=missing
        else
            d[i]=mean(disti)            # mean distance for the interval
            va[i]=sum(proddzi)/(2*o[i]) # value of the estimated variogram
        end
    end

    ### Display result if requested

    if disp==true
        
        covz1z2=cov(z1,z2)

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=scatter(d,va,
            xlimits=(-0.01*max(cl...),1.1*max(cl...)),
            markercolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Cross-variogram",
            frame=:origin
        )
        plot!(h,d,va,linecolor=:blue)
        plot!(h,[0;max(cl...)],[covz1z2;covz1z2],linestyle=:dash,linecolor=:teal)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    if disp==true
        return d,va,o,h
    else
        return d,va,o
    end
end
