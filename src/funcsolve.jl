# Numerical : funcsolve - find root of a monotonic univariate function using a bisection method

""" 
    x0=funcsolve(f,a,b,argsf...;tol=1e-6,nit=100,verb=false,kwargsf...)

Locate the root of a monotonic function of a single variable over a specified 
interval using a simple bisection method.

### Arguments and returns

* f : function -- anonymous or regular function to be minimized
* a : scalar -- lower bound of the interval
* b : scalar -- upper bound of the interval
* x0 : scalar -- value such that f(x0)=0 in [a,b]

### Optional arguments

* argsf : named tuple -- positional arguments as additional parameters for f (see below) (default value is [])
* kwargsf : named tuple -- keywords arguments as additional parameters for f (see below) (default value is [])
* tol : scalar -- maximum absolute estimation error for the location (default value is 1e-6)
* nit : scalar -- maximum number of iterations before stopping the search algorithm (default value is 100)
* verb : boolean -- verbose mode; if true, print the results at each iteration (default value is false)

### Examples

* Find the minimum of f(x)=2*x+1 over [-1,1]: 
```julia-repl
julia> x0=funcsolve(x->2*x+1,-1,1); display(x0);
```

* Same as above, with no more than 20 iterations (a warning is issued) : 
```julia-repl
julia> x0=funcsolve(x->2*x+1,-1,1;nit=20); display(x0);
```

Additional positional and keywords arguments can be passed to the function as well. E.g. :

* Same as above with k as positional argument : 
```julia-repl
julia> k=2; f=(x,k)->k*x+1; 
       x0=funcsolve(f,-1,1,k); display(x0);
```

* Same as above with k as keyword argument : 
```julia-repl
julia> k=1; f=(x;k)->2*x+k; 
       x0=funcsolve(f,-1,1;k); display(x0);
```

### Dates & authors

* Modified April 19, 2026 -- Created February 13, 2026
* Patrick Bogaert

""" 
function funcsolve(f,a,b,argsf...;tol=1e-6,nit=100,verb=false,kwargsf...)

    ### Check for inputs and keep track of initial interval

    if a>=b
        @error("funcsolve : upper bound is not greater than lower bound.")
        return
    end

    ### Keep track of initial interval

    a0=a; b0=b

    ### Check if f is possibly monotonic with a root in [a,b]

    fa0=f(a0,argsf...;kwargsf...)    # compute f(a) 
    fb0=f(b0,argsf...;kwargsf...)    # compute f(b) 

    if sign(fa0)==sign(fb0)
       @error("funcsolve : f is not monotonic or has no root in [a,b] ; f(a) and f(b) have same sign.") 
       return
    end
        
    ### Main let...do block(to avoid x being global)

    let
        x=nothing                   # initialize x value
        it=0                        # initialize counter    
        while (b-a)>tol && it<nit  
        
            it=it+1
            fa=f(a,argsf...;kwargsf...)    # compute f(a) 
            fb=f(b,argsf...;kwargsf...)    # compute f(b) 
            x=(a+b)/2                        # locate midpoint of the interval
            fx=f(x,argsf...;kwargsf...)    # compute f(x)

            if sign(fa)==sign(fx)   # if no sign change over [a,x]
                a=x                     # shift a to x
            else                    # is no sign change over [x,b]
                b=x                     # shift b to x
            end

            if verb==true
                printstyled("funcsolve - iter ",it,"\n";color = :blue)
                print("x=$x  ")
                print("f(x)=$fx  ")
                println("error=$(b-a)")
            end
        end

        if it==nit && (b-a)>tol 
            @warn("funcsolve : tolerance still exceeded while maximum number of iterations is reached.")       
        end

        fi=f(x-tol,argsf...;kwargsf...)    # compute value on the left of x
        fj=f(x+tol,argsf...;kwargsf...)    # compute value on the right of x

        if abs(b0-x)<=tol && sign(fb0)==sign(fi)
            @warn("funcsolve : no root found and reaching upper bound ; f might not be monotonic.")
        elseif abs(x-a0)<=tol && sign(fa0)==sign(fj)
            @warn("funcsolve : no root found and reaching lower bound ; f might not be monotonic.")
        end

        if sign(fi)==sign(fj)
            @warn("funcsolve : no change of sign around solution ; this is not a root.")
        end

        return x
    end
end
