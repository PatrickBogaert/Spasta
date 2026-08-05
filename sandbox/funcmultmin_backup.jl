# Numerical : funcmultmin - find minimum of a multivariate function using a direct search method

""" 
    x0=funcmultmin(f,xi,argsf...;r=0.2,tol=1e-4,nit=200,verb=false,kwargsf...)

Locate the minimum of a function of ndim variables over an unbounded 
domain using a direct search method with a factorial design star-shaped pattern. 
The algorithm does not require the function to be differentiable. 
    
Convergence might fail if there are non stationary points in the domain. Restart
using other initial guess values if there are any doubts about the result.

### Arguments and returns

* f : function -- definition of the function to be minimized
* xi : vector (ndim) -- initial guess values
* x0 :vector (ndim) -- values such that f(x0) is minimum

### Optional arguments

* argsf : named tuple -- positional arguments as additional parameters for f (see below) (default value is [])
* kwargsf : named tuple -- keywords arguments as additional parameters for f (see below) (default value is [])
* r : scalar -- radius for the search pattern, defined as a fraction of xi (default value is 0.2)
* tol : scalar -- maximum absolute estimation error for the location (default value is 1e-4)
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
julia> xi=[-1.6,1.6]; x0=funcmultmin(f1,xi)
```

Additional positional and keywords arguments can be passed to the function as well. E.g. :

* Same as above with k as positional argument : 
```julia-repl
julia>  k=2; function f2(x,k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
        xi=[-1.6,1.6]; x0=funcmultmin(f2,xi,k)
```

* Same as above with k as keyword argument : 
```julia-repl
julia> k=2; function f3(x;k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end; 
       xi=[-1.6,1.6]; x0=funcmultmin(f3,xi;k)
```

### Dates & authors

* Modified April 19, 2026 -- Created February 26, 2026
* Patrick Bogaert

""" 
function funcmultmin(f,xi,argsf...;r=0.2,tol=1e-4,nit=200,verb=false,kwargsf...)

    ### Get dimensions

    ndim=length(xi)   
    if ndim==1 
        @error("funcmultmin : dimension should be >1 ; use `funcmin` for the univariate case.")
        return
    end
    nit=ndim*nit    # modify nit accoding to the dimensions

    ### Initialize

    X=diagm(ones(ndim))                 # array of base vector for each dimension
    x=Array{Float64}(undef,ndim,2*ndim) # array of coordinates for star pattern
    fx=Vector{Float64}(undef,2*ndim)    # vector of function values at coordinates

    r0=r                                # keep track of initial radius value
    x0=xi                               # set star center at vector of initial guess

    fx0=f(x0,argsf...;kwargsf...)       # compute function value at star center
    it=0                                # initialize counter for number of iterations

    ### Main loop

    while r>tol && it<nit     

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
            printstyled("Iteration : ",it,"\n";color = :blue)
            println("x=$x0")
            println("f(x)=$fx0")          
            println("error=$r")
        end
    end

    ### Check final result

    if it==nit && r>tol 
        @warn("funcmultmin : tolerance still exceeded while maximum number of iterations is reached.")       
    end

    if r==r0
        @warn("funcmultmin : did not converge at all while maximum number of iterations is reached.")
    end

    return x0
end
