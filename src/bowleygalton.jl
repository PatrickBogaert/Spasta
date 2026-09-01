# Stats : bowleygalton - Bowley-Galton robust measure of skewness

""" 
    sk=bowleygalton(z)

Bowley-Galton robust measure of skewness [1] based on the quartiles 
of a sample.

### Arguments and returns

* z : vector (n) -- sample values
* sk : scalar -- estimated skewness based on the sample

### Examples

* Skewness computed from a sample of the standard Gaussian distribution:
```julia-repl
julia> z=randn(100,1); sk=bowleygalton(z); display(sk);
```

### References

* [1] Ekström, M. and Jammalamadaka, S.R. A general measure of skewness. 
  Statistics & Probability Letters, Vol. 82, No. 8, pp. 1559-1568, 2012.

### Dates & authors

* Modified April 21, 2026 -- Created February 12, 2026
* Patrick Bogaert

""" 
function bowleygalton(z)

    ### Check for inputs

    zs=sort(vec(z))         # make sure type is a sorted vec
    
    n=length(zs)
    if n<3
        @error("bowleygalton : skewness cannot be computed from such a small sample.")
        return
    end

    ### Compute the quartiles

    q1=quantile(zs,0.25)    # first quartile value
    q2=quantile(zs,0.50)    # second quartile value
    q3=quantile(zs,0.75)    # third quartile value

    ### Compute Bowley-Galton skewness

    sk=((q3-q2)-(q2-q1))/(q3-q1)   

    return sk
end
