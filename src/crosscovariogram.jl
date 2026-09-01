# Covariography : crosscovariogram - method-of-moments cross-covariogram estimation

""" 
    (d,co,o,h)=crosscovariogram(c1,c2,z1,z2,cl;amin=missing,amax=missing,disp=false)

Method-of-moments cross-covariogram estimation from the samples of two spatial 
random variables in any dimension. For regularly spaced values in 1D, see the 
much faster `crosscovariogram1D()` function. By contrast with the `crossvariogram` 
function, the coordinates in c1 and c2 can be partially or totally different.

### Arguments and returns

* c1 : array (n1,ndim) -- coordinates at n1 locations for the 1st variable
* c2 : array (n2,ndim) -- coordinates at n2 locations for the 2nd variable
* z1 : vector (n1) -- sample values at locations c1
* z2 : vector (n2) -- sample values at locations c2
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc+1) -- mean distances in the nc intervals (first value is 0)
* co : vector (nc+1) -- estimated cross-covariogram values (first value is the sample covariance)
* o : vector (nc+1) -- number of pairs in the nc intervals (first value is equal to n-1)
* h : object -- handle to the plot for subsequent use (only if disp=true)

For the pairs selection, each distance interval is open on the 
left and closed on the right, i.e. with (cl[i],cl[i+1]] for 
the ith interval.

The sample covariance is estimated from the set of n collocated values (i.e., 
values that are known at the same locations) for z1 and z2. If n<2, it cannot 
be estimated and the values c[1]=missing, o[1]=0 will be returned.

### Optional arguments

* amin : minimum angle (in degrees) for the pairs of points (default value is missing)
* amax : maximum angle (in degrees) for the pairs of points (default value is missing)
* disp : true for displaying the estimated cross-covariogram on a figure (default value is false)

Angles can only be used for 2D coordinates. For the pairs selection, the angle interval 
is open on the left and closed on the right, i.e. (amin,amax], with amin,amax in [-90°,90°].
Angles are counted counterclockwise from the horizontal axis. Two cases 
are handled for the angle a :

* if amin<amax, pairs that are selected are those for which a>amin and a<=amax
* if amin>amax, pairs that are selected are those for which a>amin or a<=amax

The sample covariance estimate is represented on the cross-covariogram drawing 
as a marker at a null distance.

### Examples

* Estimate a pure nugget effect cross-covariogram over the unit square (with no collocated values):
```julia-repl
julia> c1=rand(100,2); c2=rand(100,2); 
       z1=randn(100); z2=randn(100); cl=collect(0:0.05:0.5); 
       (d,co,o)=crosscovariogram(c1,c2,z1,z2,cl;disp=true); display([d co o]);
```

See also the `pairsplot()` function for some examples about the use of amin and amax.

### Dates & authors

* Modified April 23, 2026 -- Created March 04, 2026
* Patrick Bogaert

""" 
function crosscovariogram(c1,c2,z1,z2,cl;amin=missing,amax=missing,disp=false)

     ### Do unit tests and get dimensions

    (c1,z1,_,n1,_)=UT_czidx("crosscovariogram",c1,z1,[],[])
    (c2,z2,_,n2,_)=UT_czidx("crosscovariogram",c2,z2,[],[])
    (c1,c2,_,_,ndim)=UT_c1c2("crosscovariogram",c1,c2,[])
    
    nc=length(cl)-1

    ### Check for inputs

    if (!ismissing(amin) || !ismissing(amax)) && ndim!==2
        error("crosscovariogram : angles can only be used for 2D coordinates.")
        return
    end
    
    ### Build index for pairs

    (idx1,idx2)=pairsindex(n1,n2)
    isOK=Vector{Bool}(undef,(Int(n1*n2)))
    fill!(isOK,true)

    ### Compute Euclidean distances and product of differences

    dist=sqrt.(sum((c1[idx1,:] .- c2[idx2,:]).^2,dims=2))
    m1=mean(z1)
    m2=mean(z2)
    prodz=(z1[idx1].-m1).*(z2[idx2].-m2)

    ### Compute angle if required

    if !ismissing(amin) && !ismissing(amax)

        if abs(amin)>90 || abs(amax)>90
            error("crosscovariogram : angles are in degrees and must be in [-90°,90°]")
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
            @warn("crosscovariogram : there are no pairs in interval ($lb,$ub].")
            d[i]=missing           
            co[i]=missing
        else
            d[i]=mean(disti)         # mean distance for the interval
            co[i]=sum(prodzi)/o[i] # value of the estimated variogram
        end
    end

    ### Estimate covariance based on collocated values

    (idx1,idx2)=duplicate(c1,c2)    # get positions of collocatedted values
    z1temp=z1[idx1]
    z2temp=z2[idx2]

    n=length(z1temp)
    if n>1
        covz1z2=cov(z1temp,z2temp)  # if there are at least two collocated values
    else
        covz1z2=missing
    end

    ### Add covariance estimate (cross-covariogram at null distance) as first value

    pushfirst!(d,0)
    pushfirst!(co,covz1z2)
    pushfirst!(o,max(0,n-1))    # make sure o[1]=0 when n=0

    ### Display result if requested
    
    if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots
        
        h=scatter(d,co,
            xlimits=(-0.05*max(cl...),1.1*max(cl...)),
            markercolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Cross-covariogram",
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
