# Stats : yeojohnson - Yeo-Johnson monotonic power transform

""" 
    zyeo=yeojohnson(z,pow)

Apply the Yeo-Johnson monotonic power transform [1] to a vector of 
values drawn from an unspecified distribution.

### Arguments and returns

* z : vector (n) -- sample from a same continuous distribution
* pow : scalar -- power to be used
* zyeo : vector(n) -- transformed values

### Examples

* Apply the transform to a lognormally distributed sample of 1000 values:
```julia-repl
julia> z=exp.(randn(1000) .- 1); zyeo=yeojohnson(z,-1);
```

* The transform is monotonic and can be inverted. The following call of the 
  inverse transform (see the `yeojohnsoninv()` function) yields values that are 
  identical to the original ones (up to the rounding errors):
```julia-repl
julia> zz=yeojohnsoninv(zyeo,-1); display([z zz]);
```

* Estimate the value of the power so that the skewness of the sample is as  
  close as possible to 0 (see the `bowleygalton()` and `funcsolve()` functions): 
```julia-repl
julia> f=(pow,z)->bowleygalton(yeojohnson(z,pow)); a=-5; b=1; 
       powest=funcsolve(f,a,b,z); display(powest);
```

### References

* [1] Yeo, I. and Johnson, R.A. A new family of power transformations to improve 
  normality or symmetry. Biometrika, Vol. 87, No. 4, pp. 954-959, 2000.

### Dates & authors

* Modified June 11, 2026 -- Created February 12, 2026
* Patrick Bogaert

""" 
function yeojohnson(z,pow)

    ### Force z to be floating numbers (avoid integer exponentiation issues)

    z=Float64.(z)

    ### Do unit tests and get dimensions

    (z,n)=UT_z("yeojohnson",z)
    zyeo=Vector{Float64}(undef,n)

    ### Index for negative and positive values
   
    isneg=(z.<0)
    ispos=(z.>=0)

    ### Case when z<0
 
    if isequal(pow,2)
        zyeo[isneg]=-log.(-z[isneg].+1)
    else
        zyeo[isneg]=-((-z[isneg].+1).^(2-pow).-1)./(2-pow)
    end

    ### Case when z>=0

    if isequal(pow,0)
        zyeo[ispos]=log.(z[ispos].+1)
    else
        zyeo[ispos]=((z[ispos].+1).^pow.-1)./pow
    end

    return zyeo
end
