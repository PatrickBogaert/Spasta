# Covariography : crosscovariogram1D - method-of-moments cross-covariogram estimation in 1D

""" 
    (co,h)=crosscovariogram1D(z1,z2,ncl;disp=false)

Method-of-moments cross-covariogram estimation from the samples of regularly 
spaced values in 1D. For more general cases, see the `crosscovariogram` 
function. The function is defined here as Cov(Z1(x+lag),Z2(x)), where lag 
can take positive and negative integer values.

### Arguments and returns

* z1 : vector (n) -- regularly spaced sample values for the 1st variable
* z2 : vector (n) -- regularly spaced sample values for the 2nd variable
* ncl : scalar -- number of requested positive and negative lags for the estimation
* co : vector (2*ncl+1) -- estimated cross-covariogram values from -ncl to +ncl lags
* h : object -- handle to the plot for subsequent use (only if disp=true)

Values in co are co[1] for lag -ncl and co[2*ncl+1] for lag ncl, while co[ncl+1] 
is the cross-covariogram value at lag zero (i.e., the covariance value). 

### Optional arguments

* disp : boolean -- true for drawing the estimated cross-covariogram (default value is false)

The sample covariance estimate is represented on the cross-covariogram 
drawing as a marker at zero lag, while the 95% confidence bounds under the 
null hypothesis (i.e., a lack of dependence) are represented as horizontal 
dashed lines at ± 1.96\\*sqrt(std(z1)\\*std(z2)/n), where std(z1) and std(z2) 
are the standard deviations of the samples.

### Examples

* Estimate a pure nugget effect cross-covariogram with 10 lags:
```julia-repl
julia> z1=randn(1000); z2=randn(1000); 
       co=crosscovariogram1D(z1,z2,10;disp=true); display(co);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 03, 2026
* Patrick Bogaert

""" 
function crosscovariogram1D(z1,z2,ncl;disp=false)

    ### Do unit tests and get dimensions

    (z1,n1)=UT_z("crosscovariogram1D",z1)
    (z2,n2)=UT_z("crosscovariogram1D",z2)
    if n1!==n2
        @error("crosscovariogram1D : z1 and z2 must have the same length.")
        return
    else 
        n=n1
    end
    co=Vector{Float64}(undef,2*ncl+1)

    ### Main section

    m1=mean(z1)
    m2=mean(z2)

    for i in 1:ncl                              # estimation for positive lags
        prodz=(z1[1+i:n].-m1).*(z2[1:n-i].-m2)  # vector of centered products
        co[ncl+1+i]=sum(prodz)/(n-i)            # ith cross-covariogram value
    end

    for i in 1:ncl                              # estimation for negative lags
        prodz=(z1[1:n-i].-m1).*(z2[1+i:n].-m2)  # vector of centered products
        co[ncl+1-i]=sum(prodz)/(n-i)            # ith cross-covariogram value
    end

    prodz=(z1.-m1).*(z2.-m2)
    co[ncl+1]=sum(prodz)/n

    ### Display result if requested

    if disp==true

        stdz1=std(z1)
        stdz2=std(z2)   

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # switch to GR backend for Plots

        h=scatter((-ncl:ncl),co,
            xlimits=(-1.1*ncl,1.1*ncl),
            markercolor=:blue,
            legend=false,
            xlabel = "Lag",
            ylabel = "Cross-covariogram 1D",
            frame=:origin
        )
        scatter!(h,[0],[co[ncl+1]],markercolor=:red)
        plot!(h,(-ncl:ncl),co,linecolor=:blue)
        plot!(h,(-ncl:ncl),1.96*sqrt(stdz1*stdz2/n)*ones(2*ncl+1),linestyle=:dash,linecolor=:teal)
        plot!(h,(-ncl:ncl),-1.96*sqrt(stdz1*stdz2/n)*ones(2*ncl+1),linestyle=:dash,linecolor=:teal)

        display(h)
        backend(backend_init)   # change backend to initial one
  end

    if disp==true
        return co,h
    else
        return co
    end
end
