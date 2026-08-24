# Plots : qqgaussplot - plot quantile-quantile diagram using Gaussian distribution

""" 
    h=qqgaussplot(y;kwargsplot...)

Plot the quantile-quantile diagram using the standardized Gaussian distribution,
along with the line y=m+s*z and the 95% confidence bounds, where m and s are the 
mean and standard deviation of the sample values, respectively. See also the 
`qqgauss()` function to obtain the transformed values.

### Arguments and returns

* y : vector (n) -- sample values
* h : object -- handle to the plot for subsequent use

### Optional arguments

* kwargsplot : named tuple -- optional keywords attributes for the plots (see below) (default value is [])

This function uses the default GR backend for the Plots package. The chosen 
default values for kwargsplot are : `marker=:circle, color=:blue, alpha=0.5, 
linecolor=:red, linewidth=2`. Type `plotattr(:Series)` and `plotattr(:Plot)` 
for a list of existing attributes.

### Examples

* Plot the diagram for a sample drawn from a Gaussian distribution with mean 
  and standard deviation equal to 1 and 2, respectively :
```julia-repl
julia> y=randn(100)*2 .+1; 
       using Plots; h=qqgaussplot(y); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created April 20, 2026
* Patrick Bogaert

""" 
function qqgaussplot(y;kwargsplot...)

    ### Do unit test, quantile-quantile Gaussian transform and get values

    (y,n)=UT_z("qqgaussplot",y)

    y=sort(y)   # sort values for subsequent rank computation
    n=length(y)
    m=mean(y)
    s=std(y)

    z=qqgauss(y)
    minz=min(z...)
    maxz=max(z...)

    ### set default scatter arguments (user-modifiable)

    if isempty(kwargsplot)
        kwargsplot=Dict(:marker=>:circle,:color=>:blue,:alpha=>0.5,:linecolor=>:red,:linewidth=>2)     # set final default values
    else
        kwargdefault=Dict(:marker=>:circle,:color=>:blue,:alpha=>0.5)   # set initial default values
        kwargsplot=[kwargsplot...]
        nk=length(kwargsplot)                   
        for i in 1:nk                                                   
            push!(kwargdefault,kwargsplot[i][1]=>kwargsplot[i][2])      # overwrite default values
        end
        kwargsplot=kwargdefault                                         # set final default values
    end

    ### Computation for 95% confidence bounds

    fz=gausspdf.(z)
    Fz=gausscdf.(z)
    se=(s./fz) .* sqrt.(Fz .* (1 .- Fz)/n)
    lb=m .+ s*z .- 1.96*se
    ub=m .+ s*z .+ 1.96*se

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)  

    ### Plot values

    h=plot()
    scatter!(h,
        z,y;
        xlabel="z",
        ylabel="y",
        legend=false,
        kwargsplot...
    )
    plot!(h,
        [minz;maxz],[minz*s+m;maxz*s+m];
        kwargsplot...,
        markersize=0
    )
    plot!(h,
        z,[lb ub];
        kwargsplot...,
        markersize=0,
        linestyle=:dash,
        linecolor=:teal
    )

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return h 
end