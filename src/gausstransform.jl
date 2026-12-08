# Stats : gausstransform - monotonic transform from a Gaussian distribution

"""
    out=gausstransform(f,m,v;n=200)

Based on the relation y=f(z), transform a Gaussian distribution defined
over z to the corresponding distribution defined over y, where f(.) is a
strictly monotone increasing function.

This function is useful when the values for z were obtained from an initial 
transform z=g(y), where g(.) is the reciprocal of f(.), so that it converts 
a Gaussian distribution result obtained on z back to the initial y.

For the transform, the Gaussian probability distribution function (pdf) and
cumulative distribution function (cdf) defined on z are discretized at 
regularly spaced intervals over at least [m-5\\*sqrt(v),m+5\\*sqrt(v)].

### Arguments and returns

* f : function -- function y=f(z) for obtaining y from a vector z
* m : scalar -- mean of the gaussian distribution defined over z
* v : scalar -- variance of the gaussian distribution defined over z
* out : named tuple -- results for the transform y=f(z)
  * out.z : vector of z values used for discretizing the Gaussian
  * out.y : vector of corresponding y=f(z) values
  * out.fy : vector of the pdf values at out.y
  * out.Fy : vector of the cdf values at out.y
  * out.q1 : first quartile
  * out.q2 : second quartile (median)
  * out.q3 : third quartile
  * out.my : mean
  * out.vy : variance

### Optional arguments

* n : scalar -- number of regularly spaced intervals used for z (default value is 200)

### Examples

* Let us consider the transform y=exp.(z) from a Gaussian with m=0 and v=0.2:
```julia-repl
julia> f=x->exp.(x); m=0; v=0.2;
       out=gausstransform(f,m,v); using Plots; 
       h1=plot(out.z,gausspdf.(out.z;m,v);title="Gaussian pdf on z",legend=:none);
       h2=plot(out.y,out.fy;title="Transformed pdf on y",legend=:none); 
       display(h1); display(h2);
```

### Dates & authors

* Modified December 04, 2026 -- Created November 28, 2026
* Patrick Bogaert

""" 
function gausstransform(f,m,v;n=200)
    
    ### Build the range of values for the standard Gaussian

    dx=10/n
    z=collect(-5-dx/2:dx:5+dx/2)

    ### Build the Gaussian pdf and cdf

    z=z*sqrt(v).+m          # get values over at least [m-5*sqrt(v),m+5*sqrt(v)]
    fz=gausspdf.(z;m,v)     # values of the pdf
    Fz=gausscdf.(z;m,v)     # values of the cdf

    ### Check that y=f(z) is strictly monotone increasing

    y=f(z)
    dy=diff(y)
    if min(dy...)<=0
        @error("gausstransform : relationship y=f(z) is not strictly monotone increasing.")
        return
    end

    ### Build the corresponding pdf and cdf

    Fy=Fz                   # set the values of Fy
    fy=cdf2pdf(y,Fy)        # compute the pdf of y

    ### Compute values of quantiles, mean and variance

    q1=f(gaussinv(0.25;m,v))    # 1st quartile
    q2=f(gaussinv(0.5;m,v))     # 2nd quartile (median)
    q3=f(gaussinv(0.75;m,v))    # 3rd quartile

    my=trapezint([z y.*fz],z[1],z[end])
    vy=trapezint([z ((y.-m).^2).*fz],z[1],z[end])

    ### Built dictionary for results

    out=Dict{Any,Any}()
    out[:z]=z
    out[:y]=y
    out[:fy]=fy
    out[:Fy]=Fy
    out[:q1]=q1
    out[:q2]=q2
    out[:q3]=q3
    out[:my]=my
    out[:vy]=vy

    # Convert dictionary to named tuple
    
    out=NamedTuple{tuple(keys(out)...)}(values(out))    

    ### Return results

    return out
  
end