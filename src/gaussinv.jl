# Stats : gaussinv - quantile of the Gaussian cumulative distribution function

""" 
    q=gaussinv(p;m=0,v=1)

Quantile of the Gaussian cumulative distribution function (cdf),
with broadcasting possibility.

### Arguments and returns

* p : scalar -- probability for which the quantile is computed
* q : scalar -- value of the quantile for the probability p

### Optional arguments

* m : scalar -- mean of the distribution (default value is 0)
* v : scalar -- variance of the distribution (default value is 1)

### Examples

* Return q=0 for the standard Gaussian distribution when p=0.5 :

```julia-repl
julia> p=0.5; q=gaussinv(p); display(q);
```

* Return a 5 × 5 array of quantile values using broadcasting :

```julia-repl
julia> P=rand(5,5); Q=gaussinv.(P); display(Q);
```

* When p=0 and p=1, the results are z=-Inf and z=Inf, respectively, 
  but same results are obtained for values numerically too close to 0 and 1 :

```julia-repl
julia> a1=gaussinv(1e-17); a2=gaussinv(1e-16); 
       b1=gaussinv(1-1e-16); b2=gaussinv(1-1e-17);
       display([a1 a2 b1 b2]);
```


### Dates & authors

* Modified November 28, 2026 -- Created February 10, 2026
* Patrick Bogaert

""" 
function gaussinv(p;m=0,v=1)
    
    ### Check for input issues

    if p>1 || p<0
        @error("gaussinv : probability must be in [0,1].")
        return
    end

    if v<0
        @error("gaussinv : variance cannot be negative.")
        return
    end

    if isequal(v,0)
        @error("gaussinv : indeterminate result as variance is null.")
        return
    else
        q=sqrt(2)*erfinv(2*p-1);    # get the quantile from the standard Gaussian (0,1)
        q=q*sqrt(v)+m               # get the quantile of the Gaussian (m,v)
    end

    return q
end
