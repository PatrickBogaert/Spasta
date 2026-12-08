# Stats : boxcox - Box-Cox monotonic power transform

""" 
    zbox=boxcox(z,pow)

Apply the Box-Cox monotonic power transform [1] to a vector of values 
drawn from an unspecified distribution.

This transform only handles positive values. If there are negative 
values, consider shifting all values prior to the transform by adding
a positive constant c so that min((z.+c...)>0. See also the `yeojohnson` 
function for a more general power transform.

### Arguments and returns

* z : vector (n) -- sample from a same continuous distribution
* pow : scalar -- power to be used
* zbox : vector(n) -- transformed values

### Examples

* Apply the transform to a lognormally distributed sample of 1000 values :
```julia-repl
julia> z=exp.(randn(1000)); zbox=boxcox(z,0);
```

* The transform is monotonic and can be inverted. The following call of the 
  inverse transform (see the `boxcoxinv()` function) yields values that are 
  identical to the original ones (up to the rounding errors):
```julia-repl
julia> zz=boxcoxinv(zbox,0); display([z zz]);
```

* Estimate the value of the power so that the skewness of the sample is as  
  close as possible to 0 (see the `bowleygalton` and `funcsolve()` functions): 
```julia-repl
julia> f=(pow,z) -> bowleygalton(boxcox(z,pow)); 
       a=-2; b=2; powest=funcsolve(f,a,b,z); display(powest);
```

### References

* [1] Box, George E. P. and Cox, D. R. An analysis of transformations. Journal of 
  the Royal Statistical Society, Series B., Vol. 26, No. 2, pp. 211-252, 1964.

### Dates & authors

* Modified June 11, 2026 -- Created April 13, 2026
* Patrick Bogaert

""" 
function boxcox(z,pow)

    ### Force z to be floating numbers (avoid integer exponentiation issues)

    z=Float64.(z)

    ### Do unit tests and get dimensions

    (z,n)=UT_z("boxcox",z)
    zbox=Vector{Float64}(undef,n)

    ### Index for negative and positive values
   
    isnotpos=(z.<=0)
    if !iszero(sum(isnotpos))
        @error("boxcox : values cannot be negative.")
        return
    end

    ### Do the transform

    if isequal(pow,0)
        zbox=log.(z)
    else
        zbox=(z.^pow .-1)/pow
    end

    return zbox
end
