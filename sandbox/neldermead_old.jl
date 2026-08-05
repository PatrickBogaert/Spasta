# Numerical : neldermead - find minimum of a multivariate function using a Nelder-Mead simplex method

""" 
    x0=neldermead(f,xi,argsf...;r=0.2,tol=1e-4,nit=200,verb=false,kwargsf...)

Locate the minimum of a function of ndim variables over an unbounded domain
using a Nelder-Mead simplex algorithm [1]. The algorithm does not require the
function to be differentiable. 
    
Convergence might fail if there are non stationary points in the domain. 
Restart using other initial guess values if there are any doubts about 
the result.

### Arguments and returns

* f : function -- definition of the function to be minimized
* xi : vector (ndim) -- initial guess values
* x0 :vector (ndim) -- values such that f(x0) is minimum

### Optional arguments

* argsf : named tuple -- positional arguments as additional parameters for f (see below) (default value is [])
* kwargsf : named tuple -- keywords arguments as additional parameters for f (see below) (default value is [])
* tol : scalar -- maximum relative difference of function value for successive iterations (default value is 1e-4)
* r : scalar -- length for the initial simplex, defined as a fraction of xi (default value is 0.2)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 200)
* verb : boolean -- verbose mode ; if true, print the results at each iteration (default value is false)

The nit value is multiplied by ndim, as the number of iterations needed to reach the minimum 
of a ndim-variate function is expected to increase with ndim. Note too that value of r can 
adversely impact the number of iterations if chosen to low.

### Examples

* Let us first define a function to be minimized :
```julia-repl
julia> function f1(x) out=(x[1]-1)^2+(x[2]+1)^2; return out; end;
```

* Find the minimum of f1 at x0=(1,-1) starting from [-1.6,1.6] : 
```julia-repl
julia> xi=[-1.6,1.6]; x0=neldermead(f1,xi)
```

Additional positional and keywords arguments can be passed to the function as well. E.g. :

* Same as above with k as positional argument : 
```julia-repl
julia>  k=2; function f2(x,k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
        xi=[-1.6,1.6]; x0=neldermead(f2,xi,k)
```

* Same as above with k as keyword argument : 
```julia-repl
julia> k=2; function f3(x;k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
       xi=[-1.6,1.6]; x0=neldermead(f3,xi;k)

### References

* [1]  Nelder, J.A. and Mead, R. A simplex method for function minimization. The Computer Journal, Vol. 7, No. 4, pp. 308-313, 1965.

### Dates & authors

* Modified June 25, 2026 -- Created June 24, 2026
* Patrick Bogaert

""" 
function neldermead(f,xi,argsf...;r=0.2,tol=1e-4,nit=200,verb=false,kwargsf...)

    ### Get dimensions

    ndim=length(xi)   
    if ndim==1 
        @error("neldermead : dimension should be >1 ; use `funcmin` for the univariate case.")
        return
    end
    nit=ndim*nit    # modify nit accoding to the dimensions

    ### set simplex modification factors

    alpha=1     # set reflection factor
    gamma=2     # set expansion factor
    rho=0.5     # set contraction factor
    sigma=0.5   # set shrink factor

    ### Initial simplex coordinates

    X=diagm(ones(ndim))                     # array of base vector for each dimension
    x=Array{Float64}(undef,ndim,ndim+1)     # array of coordinates vectors for simplex
    fx=Vector{Float64}(undef,ndim+1)        # vector of values at simplex coordinates

    for i in 1:ndim                         # loop over the dimensions
        x[:,i]=xi+r*X[:,i]                  # build coordinates vector along ith dimension
        fx[i]=f(x[:,i],argsf...;kwargsf...) # evaluate function along ith dimensions
    end
    x[:,ndim+1]=xi                          # last coordinates vector is initial guess xi
    fx[ndim+1]=f(xi,argsf...;kwargsf...)    # evaluate function at xi

    ### Main loop starts here

    it=0                    # set iteration counter to 0
    err=Inf                 # set initial error value
    x0=NaN                  # initialize x0 (for the while loop return)

#h=plot()
    while err>tol && it<nit

        it=it+1
        shrink=false
                                            # -------- (1) sort and simplex centroid
        rk=ordinalrank(fx)                  # ranks of the values in fx
        x=x[:,rk]                           # sort columns of x based on ranks
        fx=fx[rk]                           # sort values of fx based on ranks
        x0=mean(x[:,1:ndim],dims=2)         # simplex centroid excluding worst value

        xmax=x[:,ndim+1]                    # coordinates of worst value                                                                 
        xr=x0+alpha*(x0-xmax)               # coordinates for reflection
        fxr=f(xr,argsf...;kwargsf...)       # value at reflected coordinates

        if (fxr<fx[1])                      # -------- Expansion step
            xe=x0+gamma*(xr-x0)             # coordinates for expansion
            fxe=f(xe,argsf...;kwargsf...)   # value at expansion coordinates
            if fxe<=fxr
                x[:,ndim+1]=xe              # replace worst coordinates with expended ones
            else
                x[:,ndim+1]=xr              # replace worst coordinates with reflected ones
            end
        end

        if (fx[1]<=fxr) && (fxr<fx[ndim])   # -------- Reflection step   
            x[:,ndim+1]=xr                  # replace worst coordinates with reflected ones
        end

        if (fx[ndim]<=fxr) && (fxr<fx[ndim+1]) # -------- External contraction step
            xc=x0+rho*(xr-x0)               # coordinates for contraction
            fxc=f(xc,argsf...;kwargsf...)   # value at contracted coordinates 
            if fxc<=fxr
                x[:,ndim+1]=xc
            else
                shrink=true
            end
        end

        if (fxr>=fx[ndim+1])                # -------- Internal contraction step
            xc=x0+rho*(xmax-x0)             # coordinates for contraction
            fxc=f(xc,argsf...;kwargsf...)   # value at contracted coordinates            
            if (fxc<fx[ndim+1])
                x[:,ndim+1]=xc              # replace worst coordinates with contracted one
            else
                shrink=true
            end
        end

        if shrink==true                     # -------- Shrinkage step
            for i in 2:ndim+1                   
                x[:,i]=x[:,1]+sigma*(x[:,i]-x[:,1])     # update all coordinates excluding best one
            end
        end
                                            # -------- (6) recalculate fx values
        for i in 1:ndim+1                        
            fx[i]=f(x[:,i],argsf...;kwargsf...) 
        end
                                            # -------- (7) calculate stopping criterion
        
        errvec=abs.((x[:,1]-x0)./x0)
        err=max(errvec...)                

        if verb==true
            printstyled("it=",it,"\n";color = :blue)
            println("x0=",x0)
            println("err=",err)
        end
# plot!(h,[x[1,:];x[1,1]],[x[2,:];x[2,1]])
# display(h)
    end
    
    if it==nit && err>tol 
        @warn("neldermead : tolerance still exceeded while maximum number of iterations is reached.")       
    end
    return x0
end
