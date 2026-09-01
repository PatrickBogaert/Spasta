# Covariography : crossvariogram1D - method-of-moments cross-variogram estimation in 1D

""" 
    (va,h)=crossvariogram1D(z1,z2,ncl;disp=false)

Method-of-moments cross-variogram estimation from a sample of regularly 
spaced values in 1D. For more general cases, see the `crossvariogram` 
function.

### Arguments and returns

* z1 : vector (n) -- regularly spaced sample values for the 1st variable
* z2 : vector (n) -- regularly spaced sample values for the 2nd variable
* ncl : scalar -- number of requested lags for the estimation
* va : vector (ncl) -- estimated cross-variogram values at ncl lags
* h : object -- handle to the plot for subsequent use (only if disp=true)

### Optional arguments

* disp : boolean -- true for drawing the estimated cross-variogram (default value is false)

The sample covariance estimate is represented on the cross-variogram drawing as an 
horizontal dashed line.

### Examples

* Estimate a pure nugget effect cross-variogram with 10 lags:
```julia-repl
julia> z1=randn(1000); z2=randn(1000); 
       va=crossvariogram1D(z1,z2,10;disp=true); display(va);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 04, 2026
* Patrick Bogaert

""" 
function crossvariogram1D(z1,z2,ncl;disp=false)

    ### Do unit tests and get dimensions

    (z1,n1)=UT_z("crossvariogram1D",z1)
    (z2,n2)=UT_z("crossvariogram1D",z2)
    if n1!==n2
        @error("crossvariogram1D : z1 and z2 must have the same length.")
        return
    else
        n=n1
    end
    va=Vector{Float64}(undef,ncl)

    ### Main section

    for i in 1:ncl
        proddz=(z1[1:n-i]-z1[1+i:n]).*((z2[1:n-i]-z2[1+i:n])) # vector of product of differences
        va[i]=sum(proddz)/(2*(n-i)) # ith cross-variogram value
    end

    ### Display result if requested
    
    if disp==true

        covz1z2=cov(z1,z2)

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=scatter(va,
            xlimits=(-0.01*ncl,1.1*ncl),
            markercolor=:blue,
            legend=false,
            xlabel = "Lag",
            ylabel = "Cross-variogram 1D",
            frame=:origin
        )
        plot!(h,(1:ncl),va,linecolor=:blue)
        plot!(h,[0;ncl],[covz1z2;covz1z2],linestyle=:dash,linecolor=:teal)

        display(h)
        backend(backend_init)   # change backend to initial one
    end

    if disp==true
        return va,h
    else
        return va
    end
end
