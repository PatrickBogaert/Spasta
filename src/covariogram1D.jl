# Covariography : covariogram1D - method-of-moments covariogram estimation in 1D

""" 
    (co,h)=covariogram1D(z,ncl;disp=false)

Method-of-moments covariogram estimation from a sample of regularly 
spaced values in 1D. For more general cases, see the `covariogram` 
function.

### Arguments and returns

* z : vector (n) -- regularly spaced sample values
* ncl : scalar -- number of requested lags for the estimation
* co : vector (ncl+1) -- estimated covariogram values (first value is the sample variance) 
* h : object -- handle to the plot for subsequent use (only if disp=true)

### Optional arguments

* disp : boolean -- true for drawing the estimated covariogram (default value is false)

The sample variance estimate is represented on the covariogram drawing 
as a marker at zero lag, while the 95% confidence bounds under the null 
hypothesis (i.e., a lack of dependence) are represented as horizontal 
dashed lines at ± 1.96*std(z)/sqrt(n), where std(z) is the standard 
deviation of the sample.

### Examples

* Estimate a pure nugget effect covariogram with 10 lags:
```julia-repl
julia> z=randn(1000); co=covariogram1D(z,10;disp=true); display(co);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 02, 2026
* Patrick Bogaert

""" 
function covariogram1D(z,ncl;disp=false)

    ### Do unit tests and get dimensions

    (z,n)=UT_z("covariogram1D",z)
    co=Vector{Float64}(undef,ncl)

    ### Main section 

    m=mean(z)
    for i in 1:ncl
        prodz=(z[1:n-i].-m).*(z[1+i:n].-m)  # vector of centered products
        co[i]=sum(prodz)/(n-i)              # ith covariogram value
    end

    ### Add variance estimate (covariogram at null distance) as first value

    varz=var(z)
    pushfirst!(co,varz)

    ### Display result if requested

    if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots
        
        d=collect(0:ncl)
        stdz=sqrt(varz)
        h=scatter(d[2:end],co[2:end],
            xlimits=(-0.05*ncl,1.1*ncl),
            ylimits=(1.2*min(co...,-1.96*stdz/sqrt(n)),1.1*max(co...,stdz,varz)),
            markercolor=:blue,
            legend=false,
            xlabel = "Lag",
            ylabel = "Covariogram 1D",
            frame=:origin
        )
        plot!(h,d,co,linecolor=:blue)
        scatter!(h,[d[1]],[co[1]],markercolor=:red)
        plot!(h,(1:ncl),1.96*stdz/sqrt(n)*ones(ncl),linestyle=:dash,linecolor=:teal)
        plot!(h,(1:ncl),-1.96*stdz/sqrt(n)*ones(ncl),linestyle=:dash,linecolor=:teal)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    if disp==true
        return co,h
    else
        return co
    end
end
