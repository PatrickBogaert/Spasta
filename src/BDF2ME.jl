# Stats : BDF2ME - convert a (fused) conditional pdf to a measurement error pdf

"""
    (me,ve)=BDF2ME(m,v,mf,vf;disp=false)

Convert a Gaussian (fused) conditional pdf to a measurement error (ME) 
Gaussian pdf. The conditional pdf can possibly be obtained from a Bayesian 
Data Fusion (BDF); see the `BDFgauss()` function. See too the `krigingME` 
function for the use of this ME pdf in a spatial prediction context.

### Arguments and returns

* m : scalar -- mean of the Gaussian marginal pdf
* v : scalar -- variance of the Gaussian marginal pdf
* mf : scalar/vector (n) -- means of the Gaussian (fused) conditional pdfs
* vf : scalar/vector (n) -- variances of the Gaussian (fused) conditional pdfs
* me : scalar/vector (n) -- means of the Gaussian measurement error pdfs
* ve : scalar/vector (n) -- variances of the Gaussian measurement error pdfs

If me and ve are intended to be used in the `krigingME()` function for 
characterizing the measurement error at the ith location, then me[i]
and ve[i] correspond to z[i] and v[i] in that function, respectively.

### Optional arguments

* disp : boolean -- true for drawing the various Gaussian pdfs (default value is false)

### Examples

* Compute the Gaussian ME pdf for a weakly informative conditional pdf (i.e., close to the prior pdf):
```julia-repl
julia> m=1; v=1; mf=1.1; vf=0.9;
       disp=true; (me,ve)=BDF2ME(m,v,mf,vf;disp);
```

* Compute the Gaussian ME pdf for a strongly informative conditional pdf (i.e., far from the prior pdf):
```julia-repl
julia> m=1; v=1; mf=1.5; vf=0.1;
       disp=true; (me,ve)=BDF2ME(m,v,mf,vf;disp);
```

### References

* [1] Bogaert, P. and Fasbender, D. Bayesian data fusion in a spatial prediction context: a 
  general formulation. Stochastic Environmental Research and Risk Assessment, Vol. 21, pp. 695-709, 2007.
* [2] Fasbender, D., Peeters, L., Bogaert, P. and Dassargues, A. Bayesian data fusion 
  applied to water table spatial mapping. Water Resources Research, Vol. 44, No. 12, 2008.

### Dates & authors

* Modified August 17, 2026 -- Created August 11, 2026
* Patrick Bogaert

"""
function BDF2ME(m,v,mf,vf;disp=false)

    ### Get dimensions and check inputs

    if min([vf;v]...)<=0
        @error("BDF2ME: variances must be positive.")
    end

    if max(vf...)>=v
        @error("BDF2ME: variances in vf must be lower than v.")
    end

    me=copy(mf)     
    ve=copy(vf)    

    if isa(mf,Number)   
        me=[me]         # make sure me is of type Vector
    end

    if isa(vf,Number)   
        ve=[ve]         # make sure ve is of type Vector
    end

    nm=length(me)
    nv=length(ve)
    if nm!=nv
        @error("BDF2ME: me and ve should be scalars or vectors of same length.")
    else
        n=length(me)
    end

    ### Compute the posterior mean and variance

    for i in 1:n
        inv_v=[1/vf[i];-1/v]      
        ve[i]=1/(sum(inv_v))            # variance of measurement error 

        m_over_v= (mf[i] .- m) ./ vf[i]  
        me[i]=ve[i]*sum(m_over_v) + m   # mean of measurement error 
    end
    
    ### Display distributions if needed

    if disp==true

        backend_init = backend()        # store current backend for Plots
        backend(:gr)                    # change backend to GR

        for i in 1:n
            zmin=[m;mf[i]] .- 4*sqrt.([v;vf[i]])    # get separate lower bounds for gaussian pdfs
            zmin=min(zmin...)                       # get minimum of minimums
            zmax=[m;mf[i]] .+ 4*sqrt.([v;vf[i]])    # get separate upper bounds for gaussian pdfs
            zmax=max(zmax...)                       # get maximum of maximums
            nz=100;                                 # set number of points to nz+1
            dz=(zmax-zmin)/nz                
            z=collect(zmin:dz:zmax+dz/2)            # get vector of points for drawing the pdfs

            h=plot()
            plot!(h,z,gausspdf.(z;m=m,v=v);label="marginal",linecolor=:green)
            plot!(h,z,gausspdf.(z;m=mf[i],v=vf[i]);label="conditional",linecolor=:magenta)
            plot!(h,z,gausspdf.(z;m=me[i],v=ve[i]);label="ME",linecolor=:red)
            plot!(h;xlabel="Value",ylabel="Density")
            display(h)

        end

        backend(backend_init)       # change backend to initial one
    end

    if isa(mf,Number)   # if inputs for mf was scalar
        me=me[1]            # return scalar for me
    end

    if isa(vf,Number)   # if inputs for vf was scalar
        ve=ve[1]
    end

    return me,ve
end