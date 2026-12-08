# Stats : cdf2pdf - numerical derivative of a cumulative distribution function

""" 
    f=cdf2pdf(z,F;tol=1e-6)

Probability density function (pdf) of a discretely defined cumulative
distribution function (cdf) using a finite difference quotient.  
The derivative is based on pairs of (z,F) values.

Ideally, F[1]=0.0 and F[end]=1.0 for a proper closure at the lower and upper 
bounds of z. A warning is issued when F is such that 1-(F[end]-F[1])>tol.

integration of f leads to an
estimated probability P such that abs(1-P)>tol. 

See also the `pdf2cdf()` function to get the cdf as the integral of the pdf. 

### Arguments and returns

* z : vector (n) -- sorted values for which the cdf values are known
* F : vector (n) -- cdf values at z
* f : vector (n) -- pdf values at z 

### Optional arguments

* tol : scalar -- maximum admissible error for the pdf (default value is 1e-6)

### Examples

* Let us estimate the pdf from the Gaussian cdf:
```julia-repl
julia> z=collect(-5:0.2:5); F=gausscdf.(z);
       f=cdf2pdf(z,F); ftrue=gausspdf.(z);
       using Plots; h=plot(z,[f ftrue],label=["estimated" "true"]); display(h);
```

### Dates & authors

* Modified November 26, 2026 -- Created November 26, 2026
* Patrick Bogaert
    
"""
function cdf2pdf(z,F;tol=1e-6)

    ### Check for inputs

    if min(diff(F)...)<0
        @error("cdf2pdf : cdf values must be monotonically increasing.")
        return
    end

    dz=diff(z)       # get spacing of z values
    if min(dz...)<0
        @error("cdf2pdf : values in z are not sorted in ascending order.")
        return
    end

    if 1-(F[end]-F[1])>tol
        @warn("cdf2pdf : 1-(F[end]-F[1]) > tol ; check F or increase tol.")
    end

    ### Finite differentation of the cdf

    dz1=diff(z[1:end-1])            
    dz2=diff(z[2:end])              
    dF1=diff(F[1:end-1])            # left difference of F
    dF2=diff(F[2:end])              # right difference of F
    dFdz=(dF1./dz1 .+ dF2./dz2)/2   # averaged left and right derivatives
    f=[0;dFdz;0]                    # set f(z)=0 at minimum and maximum of z

    ### Renormalize the pdf

    A=trapezint([z f],min(z...),max(z...))  # integral of the pdf
    f=f/A                                   # make sure the integral is equal to 1

    ### Return results

    return f
end