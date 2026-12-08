# Numerical : trapezint - integrate in 1D using a trapezoidal method

""" 
    A=trapezint(f,a,b;n=100)
OR\n
    A=trapezint(T,a,b;n=100)

One dimensional integration of a function between two bounds
using a simple (non adaptative) trapezoidal integration method.

### Arguments and returns

* f : function -- anonymous function that yields f(x)
* T : array (n,2) -- array where each line is a pair of values (x,f(x))
* a : scalar -- lower bound of the integral
* b : scalar -- upper bound of the integral
* A : scalar -- value of the definite integral over [a,b]

The lookup table T must be sorted in ascending order with respect 
to its first column.

### Optional arguments

* n : scalar -- number of trapezoids (default value is n=100).

If a function f is used instead of an array T, n is the number of 
intervals of same widths to be used for defining the base of the 
trapezoids.

### Examples

* Integration of f(x)=x^2 from 0 to 1:
```julia-repl
julia> A=trapezint(x->x.^2,0,1); display(I);
```

* Same as above using using a prebuilt lookup table T:
```julia-repl
julia> x=collect(0:0.01:1); T=[x x.^2]; 
       A=trapezint(T,0,1); display(I);
```

### Dates & authors

* Modified November 27, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function trapezint(f,a,b;n=100)

    ### Check for inputs

    if a>b
        @error("trapezint : lower bound exceeds upper bound.")
        return
    end

    if a==b
        return 0
    end

    ### Check for the type T,f and process accordingly

    if isa(f,Function)          # f is a function
        dz=(b-a)/n                  # compute the trapezoid width
        z=a:dz:b                    # generate range of values from lb to ub
        fz=f(z)                     # evaluate the function at these values
    end

    if isa(f,Array)             # f is a n by 2 array
    
        fa=interp1D(a,f)            # interpolate value at lower bound
        fb=interp1D(b,f)            # interpolate value at upper bound

        i=findlast(f[:,1].<=a)      # find index of closest left value
        j=findfirst(f[:,1].>=b)     # find index of closest right value

        idx=(i+1:j-1)               # range of index in [lb,ub]
        z=[a;f[idx,1];b]            # generate values from lb to ub
        fz=[fa;f[idx,2];fb]         # evaluate function at these values 
    end

    ### Compute the integral using trapezoidal rule

    n=length(z)                   # number of trapezoids
    r=0.5*fz[1:n-1]+0.5*fz[2:n];  # equivalent rectangles
    A=sum(r.*diff(z));            # total surface of rectangles

    return A
end
