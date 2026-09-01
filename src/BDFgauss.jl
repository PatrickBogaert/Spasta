# Stats : BDFgauss - naive Bayesian data fusion for Gaussian conditional pdfs

"""
    (mf,vf)=BDFgauss(m,v,mc,vc;disp=false)

Naive Bayesian data fusion (BDF) of univariate Gaussian conditional pdfs 
with respect to a Gaussian marginal pdf, so that the fused conditional pdf 
is Gaussian too. See [1,2] for more details.

### Arguments and returns

* m : scalar -- mean of the Gaussian marginal pdf
* v : scalar -- variance of the Gaussian marginal pdf
* mc : vector (n) -- means of the Gaussian conditional pdfs
* vc : vector (n) -- variances of the Gaussian conditional pdfs
* mf : scalar -- mean of the Gaussian fused conditional pdf
* vf : scalar -- variance of the Gaussian fused conditional pdf

The inequality max(v...)<v0 must hold true, i.e. all conditional variances 
must be lower than the marginal variance.

### Optional arguments

* disp : boolean -- true for drawing the various Gaussian pdfs (default value is false)

### Examples

* Do the fusion of two Gaussian pdfs with same variances:
```julia-repl
julia> m=1; v=2; mc=[2;3]; vc=[0.5;0.5];
       disp=true; (mf,vf)=BDFgauss(m,v,mc,vc;disp);
```

* Same as above with an additional less informative (i.e. closer to the marginal) pdf:
```julia-repl
julia> m=1; v=2; mc=[2;3;-0.25]; vc=[0.5;0.5;0.9];
       disp=true; (mf,vf)=BDFgauss(m,v,mc,vc;disp);
```

### References

* [1] Bogaert, P. and Fasbender, D. Bayesian data fusion in a spatial prediction context: a 
  general formulation. Stochastic Environmental Research and Risk Assessment, Vol. 21, pp. 695-709, 2007.
* [2] Fasbender, D., Peeters, L., Bogaert, P. and Dassargues, A. Bayesian data fusion 
  applied to water table spatial mapping. Water Resources Research, Vol. 44, No. 12, 2008.

### Dates & authors

* Modified August 11, 2026 -- Created August 09, 2026
* Patrick Bogaert

"""
function BDFgauss(m,v,mc,vc;disp=false)

    ### Get dimensions and check inputs

    if !isa(mc,Vector) || !isa(vc,Vector)
        @error("BDFgauss: means mc and variances vc must be vectors.")
    end

    if min([v;vc]...)<=0
        @error("BDFgauss: variances must be positive.")
    end

    if max(vc...)>=v
        @error("BDFgauss: variances vc must be lower than v.")
    end

    nm=length(mc)
    nv=length(vc)
    if nm!=nv
        @error("BDFgauss: vectors mc and vc must have same length.")
    else
        n=nm
    end

    if n==1
        @error("BDFgauss: vectors mc and vc must have a length >1.")
    end

    ### Compute the posterior mean and variance

    inv_vf=[1 ./ vc;-(n-1)/v]    
    vf=1/(sum(inv_vf))          # posterior variance

    m_over_v= (mc .- m) ./ vc  
    mf=vf*sum(m_over_v) + m     # posterior mean

    ### Display distributions if needed

    if disp==true

        backend_init = backend()    # store current backend for Plots
        backend(:gr)                # change backend to GR

        zmin=[mc;mf] .- 4*sqrt.([vc;vf])    # get separate lower bounds for gaussian pdfs
        zmin=min(zmin...)                   # get minimum of minimums
        zmax=[mc;mf] .+ 4*sqrt.([vc;vf])    # get separate upper bounds for gaussian pdfs
        zmax=max(zmax...)                   # get maximum of maximums
        nz=100;                             # set number of points to n+1
        dz=(zmax-zmin)/nz                
        z=collect(zmin:dz:zmax+dz/2)        # get vector of points for drawing the pdfs

        h=plot()
        plot!(h,z,gausspdf.(z;m=m,v=v);label="marginal",linecolor=:green)
        for i in 1:n
            plot!(h,z,gausspdf.(z;m=mc[i],v=vc[i]);label="conditional $i",linecolor=:blue)
        end
        plot!(h,z,gausspdf.(z;m=mf,v=vf);label="fused conditional",linecolor=:magenta)
        plot!(h;xlabel="Value",ylabel="Density")
        display(h)

        backend(backend_init)       # change backend to initial one
    end

    ### Return results

    return mf,vf

end


