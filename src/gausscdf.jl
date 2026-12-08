# Stats : gausscdf - Gaussian cumulative distribution function

""" 
    p=gausscdf(z;m=0,v=1)

Value of the Gaussian cumulative distribution function (cdf),
with broadcasting possibility.

### Arguments and returns

* z : scalar -- single sample value
* p : scalar -- value of the cdf at z

### Optional arguments

* m : scalar -- mean of the distribution (default value is 0)
* v : scalar -- variance of the distribution (default value is 1)

### Examples

* Return p=0.5 for the standard Gaussian cdf when z=0 :

```julia-repl
julia> z=0; p=gausscdf(z); display(p);
```

* Return a 5 × 5 array of cdf values using broadcasting :

```julia-repl
julia> Z=randn(5,5); P=gausscdf.(Z); display(P);
```

### Dates & authors

* Modified April 21, 2026 -- Created February 10, 2026
* Patrick Bogaert

""" 
function gausscdf(z;m=0,v=1)

    ### Check for input issues

    if v<0
        @error("gausscdf : variance cannot be negative.")
        return
    end

    ### Case of v=0 and general case

    if isequal(v,0)
        if z<m
           p=0
        else
           p=1
        end
    else
        z=(z-m)./sqrt(v);
        p=((erf(z/sqrt(2))+1)/2);
    end
    return p
end
