# Numerical : funcmultmin - find minimum of a multivariate function using direct search methods

""" 
    x0=funcmultmin(f,xi,argsf...;r=0.2,tol=1e-6,nit=200,verb=false,algo="neldermead",kwargsf...)

Locate the coordinates of the minimum of a function of ndim variables over an unbounded  
domain using direct search algorithms. These algorithms do not require the function to 
be differentiable.
    
Convergence might fail if there are non stationary points in the domain. 
Restart using other initial guess coordinates if there are any doubts about 
the result.

### Arguments and returns

* f : function -- definition of the function to be minimized
* xi : vector (ndim) -- initial guess for coordinates
* x0 : vector (ndim) -- coordinates such that f(x0) is minimum

### Optional arguments

* argsf : named tuple -- positional arguments as additional parameters for f (see examples below ; default value is [])
* kwargsf : named tuple -- keywords arguments as additional parameters for f (see examples below ; default value is [])
* r : scalar -- initial scaling factor for the search pattern (see algo below ; default value is 0.2)
* tol : scalar -- maximum admissible error for the location (see algo below ; default value is 1e-6)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 200)
* verb : boolean -- verbose mode; if true, print the results at each iteration (default value is false)
* algo : string -- algorithm used for the minimization (default value is "neldermead")
    * algo="neldermead" : use the Nelder-Mead simplex algorithm [1,2], with ndim+1 function evaluations 
      by iteration, where r is the scaling factor for the initial simplex (defined as a fraction of xi),  
      and tol is the maximum admissible absolute error for the coordinates at the optimum  
    * algo="factorialstar" : use a factorial design star-shaped pattern [2,3], with 2*ndim+1 function evaluations 
      by iteration, where r is the radius for the search pattern (defined as a fraction of xi and progressively 
      halfed during the iterations), and tol is the maximum admissible value for the scaling 
      factor r (i.e., the relative error for the coordinates).

In practice, the maximum number of iterations is nit*ndim, as the number of iterations needed to reach the minimum 
of a ndim-variate function is expected to increase with ndim. Note too that the value for r can 
adversely impact the number of iterations if chosen to low.

### Examples

* Let us first define a function to be minimized:
```julia-repl
julia> function f1(x) out=(x[1]-1)^2+(x[2]+1)^2; return out; end;
```

* Find the minimum of f1 at x0=(1,-1) starting from [-1.6,1.6]: 
```julia-repl
julia> xi=[-1.6,1.6]; x0=funcmultmin(f1,xi); display(x0);
```

Additional positional and keywords arguments can be passed to the function as well. E.g.:

* Same as above with k as positional argument: 
```julia-repl
julia>  k=2; function f2(x,k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
        xi=[-1.6,1.6]; x0=funcmultmin(f2,xi,k); display(x0);
```

* Same as above with k as keyword argument: 
```julia-repl
julia> k=2; function f3(x;k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
       xi=[-1.6,1.6]; x0=funcmultmin(f3,xi;k); display(x0);
```

### References

* [1] Nelder, J.A. and Mead, R. A simplex method for function minimization. The Computer Journal, Vol. 7, No. 4, 
      pp. 308-313, 1965.
* [2] Lewis, R.M. and Torczon, V. Pattern search algorithms for bound constrained minimization. Society for 
      Industrial and Applied Mathematics (SIAM) Journal on Optimization, Vol. 9, No. 4, pp. 1082-1099, 1999.
* [3] Lewis, R.M., Torczon, V. and Trosset, M.W. Direct search methods: then and now. Journal of Computational 
      and Applied Mathematics, Vol. 124, pp. 191-207, 2000.

### Dates & authors

* Modified July 05, 2026 -- Created February 26, 2026
* Patrick Bogaert

""" 
function funcmultmin(f,xi,argsf...;r=0.2,tol=1e-6,nit=200,verb=false,algo="neldermead",kwargsf...)

    ### Chose the optimization algorithm

    if algo=="neldermead"
        x0=_neldermead(f,xi,argsf...;r,tol,nit,verb,kwargsf...)
        return x0
    end
    if algo=="factorialstar"
        x0=_factorialstar(f,xi,argsf...;r,tol,nit,verb,kwargsf...)
    end

    return x0
end

# ============ Nelder-mead simplex direct search algorithm (default choice)

"""
    _neldermead(...)

Undocumented function used by the `funcmultmin()` function only.
Arguments and returns are the same as for `funcmultmin`.

"""
function _neldermead(f,xi,argsf...;r,tol,nit,verb,kwargsf...)

### Get dimensions

    ndim=length(xi)
    if ndim==1
        @error("funcmultin [neldermead] : dimension should be >1 ; use `funcmin` for the univariate case.")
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

        if fxr<fx[1]                      # expansion : reflection is better than best point
            xe=x0+gamma*(xr-x0)
            fxe=f(xe,argsf...;kwargsf...)
            if fxe<fxr
                x[:,ndim+1]=xe
                fx[ndim+1]=fxe
            else
                x[:,ndim+1]=xr
                fx[ndim+1]=fxr
            end
        elseif fx[1]<=fxr<fx[ndim]      # simple reflection
            x[:,ndim+1]=xr
            fx[ndim+1]=fxr
        else
                                            # contraction
            if fxr<fx[ndim+1]               # external contraction
                xc=x0+rho*(xr-x0)
                fxc=f(xc,argsf...;kwargsf...)
                if fxc<=fxr
                    x[:,ndim+1]=xc
                    fx[ndim+1]=fxc
                else
                    shrink=true
                end
            else                                # internal contraction
                xc=x0+rho*(xmax-x0)
                fxc=f(xc,argsf...;kwargsf...)
                if fxc<fx[ndim+1]
                    x[:,ndim+1]=xc
                    fx[ndim+1]=fxc
                else
                    shrink=true
                end
            end

            # (5) Reduction (shrink) if contraction fails

            if shrink==true
                for i in 2:ndim+1
                    x[:,i]=x[:,1]+sigma*(x[:,i]-x[:,1])
                    fx[i]=f(x[:,i],argsf...;kwargsf...)
                end
            end
        end

        # (6) Stopping criterion

        errvec=abs.(x[:,1]-x0)  # absolute difference between centroid and best point
        err=maximum(errvec)

        # (7) Display results if required

        if verb==true
            printstyled("funcmultmin [neldermead] - iter ",it,"\n";color = :blue)
            println("x=$(x[:,1])")
            println("f(x)=$(fx[1])  error=$err")
        end

    end

    if it==maxit && err>tol
        @warn("funcmultmin [neldermead] : tolerance still exceeded while maximum number of iterations is reached.")       
    end

    return x[:,1]  # return the best point

end

# ============ Factorial design start-shape pattern direct search algorithm

"""
    _factorialstar(...)

Undocumented function used by the `funcmultmin()` function only.
Arguments and returns are the same as for `funcmultmin`.

"""
function _factorialstar(f,xi,argsf...;r,tol,nit,verb,kwargsf...)
    
    ### Get dimensions

    ndim=length(xi)   
    if ndim==1 
        @error("funcmultmin [factorialstar] : dimension should be >1 ; use `funcmin` for the univariate case.")
        return
    end
    maxit=ndim*nit      # modify nit accoding to the dimensions

    ### Initialize

    X=diagm(ones(ndim))                 # array of base vector for each dimension
    x=Array{Float64}(undef,ndim,2*ndim) # array of coordinates for star pattern
    fx=Vector{Float64}(undef,2*ndim)    # vector of function values at coordinates

    r0=r                                # keep track of initial radius value
    x0=xi                               # set star center at vector of initial guess

    fx0=f(x0,argsf...;kwargsf...)       # compute function value at star center
    it=0                                # initialize counter for number of iterations

    ### Main loop

    while r>tol && it<maxit     

        it=it+1

        for i in 1:ndim                 # loop over the dimensions
            x[:,i]=x0-r*X[:,i]              # build 1st part of coordinates for star
            x[:,i+ndim]=x0+r*X[:,i]         # build 2nd part of coordinates for star 
 
            fx[i]=f(x[:,i],argsf...;kwargsf...)              # evaluate function at 1st part of coordinates
            fx[i+ndim]=f(x[:,i+ndim],argsf...;kwargsf...)    # evaluate function at 2nd part of coordinates 
        end

        (fmin,idx)=findmin(fx)          # find the minimum value and its index in fx
        
        idx=idx[1]                          # just in case there is a tie for the minimum
        if fmin<fx0                         # if one x has lower fx value than center xc
            x0=x[:,idx]                         # set the new center at these coordinates
            fx0=f(x0,argsf...;kwargsf...)       # compute function at the new center
        else                                # else
            r=r/2                               # reduce the size of the star pattern
        end

        if verb==true
            printstyled("funcmultmin [factorialstar] - iter ",it,"\n";color = :blue)
            println("x=$x0")
            println("f(x)=$fx0  error=$r")
        end
    end

    if it==maxit && r>tol 
        @warn("funcmultmin [factorialstar] : tolerance still exceeded while maximum number of iterations is reached.")       
    end

    return x0
    
end