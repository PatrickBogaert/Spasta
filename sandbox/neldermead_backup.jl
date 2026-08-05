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
* tol : scalar -- maximum absolute estimation error for the location (default value is 1e-4)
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

* [1] Nelder, J.A. and Mead, R. A simplex method for function minimization. The Computer Journal, Vol. 7, No. 4, pp. 308-313, 1965.

### Dates & authors

* Modified June 25, 2026 -- Created June 24, 2026
* Patrick Bogaert

""" 
function neldermead(f,xi,argsf...;r=0.2,tol=1e-4,nit=200,verb=false,kwargsf...)

    ### Get dimensions

    ndim=length(xi)
    if ndim==1
        @error("neldermead : dimension should be >1 ; use `funcmin` for the univariate case.")
        return nothing
    end
    maxit=ndim*nit  # modify nit accoding to the dimensions

    ### Nelder-Mead parameters

    alpha=1.0       # reflection
    gamma=2.0       # expansion
    rho=0.5         # contraction
    sigma=0.5       # shrink

    ### Initial simplex coordinates

    X=diagm(ones(ndim))                     # array of base vector for each dimension
    x=Matrix{Float64}(undef,ndim,ndim+1)    # array of coordinates vectors for simplex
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

    while err>tol && it<maxit
        
        it=it+1
        shrink=false

        # (1) Sort points according to the fx values

        r=sortperm(fx)
        x=x[:,r]
        fx=fx[r]

        # (2) Simple centroid (excluding worst point)

        x0=vec(mean(x[:,1:ndim],dims=2))
    
        # (3) Worst point (currently last one) and reflected point xr

        xmax=x[:,ndim+1]
        xr=x0+alpha*(x0-xmax)
        fxr=f(xr,argsf...;kwargsf...)

        # (4) Updating steps

        if fxr < fx[1]                      # expansion : reflection is better than best point
            xe = x0 + gamma * (xr - x0)
            fxe = f(xe, argsf...; kwargsf...)
            if fxe < fxr
                x[:, ndim + 1] = xe
                fx[ndim + 1] = fxe
            else
                x[:, ndim + 1] = xr
                fx[ndim + 1] = fxr
            end
        elseif fx[1] <= fxr < fx[ndim]      # simple reflection
            x[:, ndim + 1] = xr
            fx[ndim + 1] = fxr
        else
                                            # contraction
            if fxr < fx[ndim + 1]               # external contraction
                xc = x0 + rho * (xr - x0)
                fxc = f(xc, argsf...; kwargsf...)
                if fxc <= fxr
                    x[:, ndim + 1] = xc
                    fx[ndim + 1] = fxc
                else
                    shrink = true
                end
            else                                # internal contraction
                xc = x0 + rho * (xmax - x0)
                fxc = f(xc, argsf...; kwargsf...)
                if fxc < fx[ndim + 1]
                    x[:, ndim + 1] = xc
                    fx[ndim + 1] = fxc
                else
                    shrink = true
                end
            end

            # (5) Reduction (shrink) if contraction fails

            if shrink==true
                for i in 2:ndim + 1
                    x[:, i] = x[:, 1] + sigma * (x[:, i] - x[:, 1])
                    fx[i] = f(x[:, i], argsf...; kwargsf...)
                end
            end
        end

        # (6) Stopping criterion

        errvec=abs.(x[:,1]-x0)  # absolute difference between centroid and best point
        err=maximum(errvec)

        # (7) Display results if required

        if verb==true
            printstyled("Iteration : ",it,"\n";color = :blue)
            println("x=$(x[:,1])")
            println("f(x)=$(fx[1])")           
            println("error=$err")
        end

    end

    if it==maxit && err>tol
        @warn("neldermead : tolerance still exceeded while maximum number of iterations is reached.")       
    end

    return x[:,1]  # return the best point
end
