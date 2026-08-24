# Stats : kerneldensity - kernel estimation of the probability density function

""" 
    (zk,fk)=kerneldensity(z,s;nn=false,w=missing,nk=100,k=6.0,tol=1e-6)

Non parametric estimation of the probability density function (pdf) 
using a Gaussian kernel.

### Arguments and returns

* z : vector (n) -- sampled values
* s : scalar -- length scale parameter that defines the amount of smoothing
* zk : vector (nk) -- regularly spaced values at which the pdf is estimated
* fk : vector (nk) -- estimated values of the pdf at zk

The length scale parameter corresponds to the standard deviation (std) of 
the Gaussian pdf.

### Optional arguments

* nn : boolean -- true if only non negative values are admissible for z (default value is false)
* w : vector (n) -- positive weights associated to z (default value is missing)
* nk : scalar -- number of values to be used for zk (default value is 100)
* k : scalar -- set lower/upper bound of zk at min./max. of z ± k*s (default value is 6.0)
* tol : scalar -- maximum admissible error for the integral of the pdf (default value is 1e-6)

When nn is true, an odd symmetry trick is used for forcing f(z)=0 when z=0.

### Examples

* Estimate the pdf using a random sample from the standard Gaussian distribution :

```julia-repl
julia> z=randn(100); (zk,fk)=kerneldensity(z,0.4); 
       using Plots; h=plot(zk,fk); display(h);
```

* Estimate the pdf using a random sample from the lognormal distribution (with a warning issued) :

```julia-repl
julia> z=exp.(randn(100)); (zk,fk)=kerneldensity(z,1;nn=true); 
       h=plot(zk,fk); display(h);
```

* Numerous methods exist for estimating at best the length scale parameter. Classical ones are :

  * Scott's rule of thumb [1] : `s=1.06*std(z)*n^(-1/5)`
  * Silverman's rule of thumb [2] : `s=0.9*min(std(z),iqr(z)/1.35)*n^(-1/5)`

  where std(z) is the estimated standard deviation and iqr(z) is the intequartile range. As an illustration :

```julia-repl
julia> using StatsBase, Plots; n=100; z=randn(n); 
       s1=1.06*std(z)*n^(-1/5); s2=0.9*min(std(z),iqr(z)/1.35)*n^(-1/5);
       (zk1,fk1)=kerneldensity(z,s1); (zk2,fk2)=kerneldensity(z,s2);
       h=plot([zk1 zk2],[fk1 fk2],label=["Scott" "Silverman"]); display(h)
```

### References

* [1] Scott, David W. On optimal and data-based histograms. Biometrika, Vol. 66, No. 3, pp. 605-610, 1979.
* [2] Silverman, B.W. Density Estimation for Statistics and Data Analysis. Monographs on Statistics 
  and Applied Probability, Chapman & Hall/CRC, London, 1986. 

### Dates & authors

* Modified April 22, 2026 -- Created February 17, 2026
* Patrick Bogaert

""" 
function kerneldensity(z,s;nn=false,w=missing,nk=100,k=6.0,tol=1e-6)

    ### Check for inputs

    if min(z...) < 0 && nn==true
        @error("kerneldensity : setting nn=true is not valid when z contains negative values.")
        return
    end

    if !ismissing(w) && length(w)!==length(z)
        @error("kerneldensity : vectors z and w must have the same lengths.")
        return
    end

    ### Get dimensions

    if nn==false                # if only non negative values are possible
        lb=min(z...)-k*s        # set automatically the upper bound
    elseif nn==true             # else lower bound is set to 0
        lb=0
    else
        @error("kerneldensity : nn should be true or false (default value is false).")
        return
    end

    ub=max(z...)+k*s                # set automatically the upper bound
    dk=(ub-lb)/(nk-1)               # regular spacing for zk
    zk=collect(lb-dk:dk:ub+1.5*dk)  # regularly spaced vector zk with left and right margins
    nk=length(zk)
    fk=zeros(nk)
    n=length(z) 

    ### Build weights if needed

    if ismissing(w)
        w=ones(n)
    end

    ### Pre-processing for the case nn=true

    if nn==true
        w=[-reverse(w);w]   # use a symmetry trick for forcing fz=0 when z=0
        z=[-reverse(z);z]
    end

    ### Compute the raw kernel density estimate 

    v=s^2
    m=0
    for i in eachindex(z)       
        fk=fk+w[i]*gausspdf.(zk.-z[i];m,v)   
    end
    fk=fk/sum(w[w.>0])    # normalize so integral is equal to 1

    ### Check for possible missing parts of the probability

    if nn==true
        Ilb=0.5*dk*(fk[1]+fk[2])    # check for integral on left margin if needed
        if Ilb>tol
             @warn("kerneldensity : integral below lowest zk values is > tol ; increase k.")
        end
    end

    Iub=0.5*dk*(fk[end-1]+fk[end])  # check for integral on right margin
    if Iub>tol
        @warn("kerneldensity : integral above highest zk values is > tol ; increase k.")
    end

    zk=zk[2:end-1]    # delete zk values for left and right margins
    fk=fk[2:end-1]    # delete fk values for left and right margins

    fk[1]=0     # force pdf to close to 0 at lower bound
    fk[end]=0   # force pdf to close to 0 at upper bound

    I=0.5*dk*sum((fk[1:end-1]+fk[2:end]))   # compute the integral

    if abs(1-I)I>tol
        @warn("kerneldensity : error on  the pdf integral is > tol ; increase nk or tol.")
    end

    fk=fk/I # make sure integral is equal to 1

    return zk,fk
end
