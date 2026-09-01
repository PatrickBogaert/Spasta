# Stats : gausspdf - Gaussian probability density function

""" 
    f=gausspdf(z;m=0,v=1)

Value of the Gaussian probability density function (pdf),
with broadcasting possibility.

### Arguments and returns

* z : scalar -- single sample value
* f : scalar -- value of the pdf at z

### Optional arguments

* m : scalar -- mean of the distribution (default value is 0)
* v : scalar -- variance of the distribution (default value is 1)

### Examples

* Return the mode of the standard Gaussian pdf when z=0 :

```julia-repl
julia> z=0; f=gausspdf(z); display(f);
```

* Return a 5 × 5 array of pdf values using broadcasting :

```julia-repl
julia> Z=randn(5,5); F=gausspdf.(Z); display(F);
```

### Dates & authors

* Modified April 21, 2026 -- Created February 10, 2026
* Patrick Bogaert

""" 
function gausspdf(z;m=0,v=1)

    ### Check for input issues

    if v<0
        @error("gausspdf : variance cannot be negative.")
        return
    end

    ### Case of v=0 and general case

    if iszero(v)
        if z==m
           f=Inf
        else
           f=0
        end
    else
        A=1/sqrt(2*pi*v)
        f=A*exp(-0.5*(z-m)^2/v)
    end
    return f
end
