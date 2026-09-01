# Numerical : funcmin - find minimum of a univariate function using a bisection method

""" 
    x0=funcmin(f,a,b,argsf...;tol=1e-6,nit=100,verb=false,kwargsf...)

Locate the minimum of a function of a single variable over a specified 
interval using a bisection method.

### Arguments and returns

* f : function -- anonymous or regular function to be minimized
* a : scalar -- lower bound of the interval
* b : scalar -- upper bound of the interval
* x0 : scalar -- value such that f(x0) is minimum in [a,b]

### Optional arguments

* argsf : named tuple -- positional arguments as additional parameters for f (see below) (default value is [])
* kwargsf : named tuple -- keywords arguments as additional parameters for f (see below) (default value is [])
* tol : scalar -- maximum absolute estimation error for the location (default value is 1e-6)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 100)
* verb : boolean -- verbose mode; if true, print the results at each iteration (default value is false)

### Examples

* Locate the minimum of f(x)=(x-0.5)^2 over [-1,1]:
```julia-repl
julia> x0=funcmin(x->(x-0.5)^2,-1,1); display(x0);
```

* Same as above, with no more than 20 iterations (a warning is issued):
```julia-repl
julia> x0=funcmin(x->(x-0.5)^2,-1,1;nit=20); display(x0);
```

Additional positional and keywords arguments can be passed to the function as well. E.g.:

* Same as above with k as positional argument:
```julia-repl
julia> k=0.5; f=(x,k)->(x-k)^2; x0=funcmin(f,-1,1,k); display(x0);
```

* Same as above with k as keyword argument:
```julia-repl
julia> k=2; f=(x;k)->(x-0.5)^k; x0=funcmin(f,-1,1;k); display(x0);
```

### Dates & authors

* Modified April 19, 2026 -- Created February 12, 2026
* Patrick Bogaert

""" 
function funcmin(f,a,b,argsf...;tol=1e-6,nit=100,verb=false,kwargsf...)

    ### Check for inputs and keep track of initial interval

    if a>=b
        @error("funcmin : upper bound is not greater than lower bound.")
        return
    end
    a0=a; b0=b

    ### Main let...do block(to avoid x being global)

    let
        x=nothing                   # initialize x value
        it=0                        # initialize counter    
        while (b-a)>tol && it<nit  

            it=it+1
            x=(a+b)/2           # locate midpoint of the interval
            fxi=f(x-tol,argsf...;kwargsf...)    # compute f(x) value at left of x
            fxj=f(x+tol,argsf...;kwargsf...)    # compute f(x) value at right of x

            if (fxj-fxi)>0      # if slope is >=0
                b=x                 # set the upper bound to x
            else                # if slope <0
                a=x                 # set the lower bound to a
            end

            if verb==true
                fx=f(x,argsf...;kwargsf...)         # compute f(x) value at x
                printstyled("funcmin - iter ",it,"\n";color = :blue)
                print("x=$x  ")
                print("f(x)=$fx  ")                
                println("error=$(b-a)")
            end
        end

        ### Check final result

        if it==nit && (b-a)>tol 
            @warn("funcmin : tolerance still exceeded while maximum number of iterations is reached.")       
        end

        if abs(b0-x)<=tol
            @warn("funcmin : minimum of f is not distinct from upper bound.")
        elseif abs(x-a0)<=tol
            @warn("funcmin : minimum of f is not distinct from lower bound.")
        end

        return x
    end
end
