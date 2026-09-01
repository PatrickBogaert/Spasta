# Covariography : covariogramCI - method-of-moments covariogram bootstrapping

""" 
    (d,co,o,lb,ub,h)=covariogramCI(c,z,cl;nsim=1000,conflev=0.95,disp=false)

Method-of-moments covariogram estimate and its bootstrapped confidence 
intervals (CI) per distance interval for the null hypothesis (H0) using 
a sample from a spatial random variable, where H0 is the lack of spatial 
dependence (i.e., a pure nugget effect).

For speed improvement, this function uses the `cz2vaco()` function instead
of the `covariogram()` function.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- samples values at locations c
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc+1) -- mean distances in the nc intervals (first value is 0)
* co : vector (nc+1) -- estimated variogram values (first value is the sample variance)
* o : vector (nc+1) -- number of pairs in the nc intervals (first value is equal to n-1)
* lb : vector (nc+1) -- estimated CI lower bounds under H0
* ub : vector (nc+1) -- estimated CI upper bounds under H0
* h : object -- handle to the plot for subsequent use (only if disp=true)

For the pairs selection, each distance interval is open on the 
left and closed on the right, i.e. with (cl[i],cl[i+1]] for 
the ith interval.

### Optional arguments

* nsim : scalar -- number of boostrap samples that are drawn (default value is 1000)
* conflev : scalar -- confidence level for computing the CI (default value is 0.95)
* disp : boolean -- true for drawing the estimated covariogram (default value is false)

The sample variance estimate is represented on the covariogram drawing 
as a marker at a null distance, while the estimated CI bounds (i.e. the 
CI on the sample variance) are represented as horizontal bars. For non-null 
distances, the CI bounds under H0 are represented as dashed curves. 

### Examples

* Estimate a pure nugget effect covariogram on the unit square,
  along with its 95% boostrapped CI:
```julia-repl
julia> c=rand(100,2); z=randn(100); cl=collect(0:0.05:0.5);
       (d,co,o,lb,ub)=covariogramCI(c,z,cl;disp=true); 
       display([d co o lb ub]);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 09, 2026
* Patrick Bogaert

""" 
function covariogramCI(c,z,cl;nsim=1000,conflev=0.95,disp=false)

    ### Do unit tests and get dimensions

    (c,z,_,n,_)=UT_czidx("covariogramCI",c,z,[],[])
    nc=length(cl)-1

    Var=Vector{Union{Int,Float64}}(undef,nsim)
    C=Array{Union{Missing,Int,Float64}}(undef,nc,nsim)
    lb=Vector{Union{Missing,Int,Float64}}(undef,nc)
    ub=Vector{Union{Missing,Int,Float64}}(undef,nc)
    idx=collect(1:nsim)

    ### Compute the regular covariogram

    f=(z1,z2)->z1*z2
    (d,co,o)=cz2vaco(c,z,cl,f)

    if ismissing(sum(co))
        error("covariogramCI : some distance intervals have no pairs ; change interval bounds")
        return
    end

    ### Compute the boostrapped variograms

    for i in 1:nsim   

        # build the boostrap sample

        zboot=Vector{Union{Int,Float64}}(undef,n)
        for j in 1:n           
            zboot[j]=sample(z)
        end

        # compute the variogram and store v values

        (d,ci,o)=cz2vaco(c,zboot,cl,f)
        Var[i]=var(zboot)
        C[:,i]=ci

    end

    ### Extract the lower and upper bounds for non-null distances

    alpha=1-conflev
    for i in 1:nc
        ci=sort(C[i,:])
        lb[i]=interp1D(nsim*alpha/2,[idx ci])       # interpolate at alpha/2
        ub[i]=interp1D(nsim*(1-alpha/2),[idx ci])   # interpolate at 1-alpha/2
    end

    ### Extract the lower and upper boubnds for null distance (i.e., sample variance)

    Var=sort(Var)
    varlb=interp1D(nsim*alpha/2,[idx Var])
    varub=interp1D(nsim*(1-alpha/2),[idx Var])

    ### Join values at null and non-null distance for returns and display

    d=[0;d]
    co=[var(z);co]
    o=[n-1;o]

    lb=[varlb;lb]
    ub=[varub;ub]

    ### Display result if requested

     if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots
        
        h=plot(d,co,
            xlimits=(-0.05*max(cl...),1.1*max(cl...)),
            linecolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Covariogram",
            frame=:origin
        )
        plot!(h,d[2:end],ub[2:end],
            linecolor=:teal,
            linestyle=:dash
        )
        plot!(h,d[2:end],lb[2:end],
            linecolor=:teal,
            linestyle=:dash
        )
        scatter!(h,d,co,markercolor=:blue)
        scatter!(h,[d[1]],[co[1]],markercolor=:red)
        plot!(h,
            [-0.025*max(cl...),+0.025*max(cl...)],[ub[1],ub[1]],
            linecolor=:red
        )
        plot!(h,
            [-0.025*max(cl...),+0.025*max(cl...)],[lb[1],lb[1]],
            linecolor=:red
        )

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    ### Returns

    if disp==true
        return d,co,o,lb,ub,h
    else
        return d,co,o,lb,ub
    end

end