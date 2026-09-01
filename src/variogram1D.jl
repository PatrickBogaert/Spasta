# Covariography : variogram1D - method-of-moments variogram estimation in 1D

""" 
    (va,h)=variogram1D(z,ncl;disp=false)

Method-of-moments variogram estimation from the samples of regularly 
spaced values in 1D. For more general cases, see the `variogram` 
function.

### Arguments and returns

* z : vector (n) -- regularly spaced sample values
* ncl : scalar -- number of requested lags for the estimation
* va : vector (ncl) -- estimated variogram values at ncl lags
* h : object -- handle to the plot for subsequent use (only if disp=true)

### Optional arguments

* disp : boolean -- true for drawing the estimated variogram (default value is false)

The sample variance estimate is represented on the variogram drawing as an 
horizontal dashed line.

### Examples

* Estimate a pure nugget effect variogram with 10 lags:
```julia-repl
julia> z=randn(1000); va=variogram1D(z,10;disp=true);
       display(va);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 02, 2026
* Patrick Bogaert

""" 
function variogram1D(z,ncl;disp=false)

    ### Do unit tests and get dimensions

    (z,n)=UT_z("variogram1D",z)
    va=Vector{Float64}(undef,ncl)

    ### Main section 

    for i in 1:ncl
        dz2=(z[1:n-i]-z[1+i:n]).^2      # vector of squared differences
        va[i]=sum(dz2)/(2*(n-i))        # ith variogram value
    end

    ### Display result if requested

    if disp==true
        
        varz=var(z)

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=plot(va,
            xlimits=(-0.01*ncl,1.1*ncl),
            ylimits=(-0.01*var(z),1.1*max(va...,varz)),
            linecolor=:blue,legend=false,
            xlabel = "Lag",
            ylabel = "Variogram 1D",
            frame=:origin
        )
        plot!(h,[0;ncl],[varz;varz],linestyle=:dash,linecolor=:teal)
        scatter!(h,(1:ncl),va,markercolor=:blue)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    ### Returns

    if disp==true
        return va,h
    else
        return va
    end
end
