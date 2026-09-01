# Covariography : variogramCI - method-of-moments variogram bootstrapping

""" 
    (d,va,o,lb,ub,h)=variogramCI(c,z,cl;nsim=1000,conflev=0.95,disp=false)

Method-of-moments variogram estimate and its bootstrapped confidence 
intervals (CI) per distance interval for the null hypothesis (H0) using 
a sample from a spatial random variable, where H0 is the lack of spatial 
dependence (i.e., a pure nugget effect).

For speed improvement, this function uses the `cz2vaco()` function instead
of the `variogram()` function.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- samples values at locations c
* cl : vector (nc+1) -- bounds of the distance intervals
* d : vector (nc) -- mean distances in the nc intervals
* va : vector (nc) -- estimated variogram values
* o : vector (nc) -- number of pairs in the nc intervals
* lb : vector (nc) -- estimated CI lower bounds under H0
* ub : vector (nc) -- estimated CI upper bounds under H0
* h : object -- handle to the plot for subsequent use (only if disp=true)

For the pairs selection, each distance interval is open on the 
left and closed on the right, i.e. with (cl[i],cl[i+1]] for 
the ith interval.

### Optional arguments

* nsim : scalar -- number of boostrap samples that are drawn (default value is 1000)
* conflev : scalar -- confidence level for computing the CI (default value is 0.95)
* disp : boolean -- true for drawing the estimated variogram (default value is false)

The sample variance estimate is represented on the variogram drawing as an 
horizontal dashed line, while the CI bounds under H0 are represented as 
dashed curves.

### Examples

* Estimate a pure nugget effect variogram on the unit square,
  along with its 95% boostrapped CI:
```julia-repl
julia> c=rand(100,2); z=randn(100); cl=collect(0:0.05:0.5);
       (d,va,o,lb,ub)=variogramCI(c,z,cl;disp=true);
       display([d va o lb ub]);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 09, 2026
* Patrick Bogaert

""" 
function variogramCI(c,z,cl;nsim=1000,conflev=0.95,disp=false)

    ### Do unit tests and get dimensions

    (c,z,_,n,_)=UT_czidx("variogramCI",c,z,[],[])
    nc=length(cl)-1

    V=Array{Union{Missing,Int,Float64}}(undef,nc,nsim)
    lb=Vector{Union{Missing,Int,Float64}}(undef,nc)
    ub=Vector{Union{Missing,Int,Float64}}(undef,nc)
    idx=collect(1:nsim)

    ### Compute the regular variogram

    f=(z1,z2)->0.5*(z1-z2).^2
    (d,va,o)=cz2vaco(c,z,cl,f)

    if ismissing(sum(va))
        @error("variogramCI : some distance intervals have no pairs ; change intervals bounds.")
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

        (d,vi,o)=cz2vaco(c,zboot,cl,f)
        V[:,i]=vi

    end

    ### Extract the lower and upper bounds

    alpha=1-conflev
    for i in 1:nc
        vi=sort(V[i,:])
        lb[i]=interp1D(nsim*alpha/2,[idx vi])       # interpolate at alpha/2
        ub[i]=interp1D(nsim*(1-alpha/2),[idx vi])   # interpolate at 1-alpha/2
    end

    ### Display result if requested

     if disp==true

        varz=var(z)

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=plot(d,va,
            xlimits=(-0.01*max(cl...),1.1*max(cl...)),
            ylimits=(-0.01*varz,1.1*max(ub...,varz)),
            linecolor=:blue,
            legend=false,
            xlabel = "Distance",
            ylabel = "Variogram",
            frame=:origin
        )
        plot!(h,d,ub,
            linecolor=:teal,
            linestyle=:dash
        )
        plot!(h,d,lb,
            linecolor=:teal,
            linestyle=:dash
        )
        plot!(h,[0;max(cl...)],[varz;varz],linestyle=:dash,linecolor=:blue)
        scatter!(h,d,va,markercolor=:blue)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    ### Returns

    if disp==true
        return d,va,o,lb,ub,h
    else
        return d,va,o,lb,ub
    end

end