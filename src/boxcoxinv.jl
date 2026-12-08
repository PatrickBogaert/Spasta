# Stats : boxcoxinv - inverse Box-Cox monotonic power transform

""" 
    z=boxcoxinv(zbox,pow)

Apply the inverse Box-Cox monotonic power transform to a vector 
of values. See the `boxcox()` function for information about the 
initial transform.

### Arguments and returns

* zbox : vector (n) -- previously transformed values
* pow : scalar -- power that has been used
* z : vector (n) -- values from the original distribution

### Dates & authors

* Modified June 11, 2026 -- Created April 13, 2026
* Patrick Bogaert

""" 
function boxcoxinv(zbox,pow)

    ### Force zbox to be floating numbers (avoid integer exponentiation issues)

    zbox=Float64.(zbox)

    ### Do unit tests and get dimensions

    (zbox,n)=UT_z("boxcoxinv",zbox)
    z=Vector{Float64}(undef,n)

    ### Do the inverse transform

    if isequal(pow,0)
        z=exp.(zbox)
    else
        z=(zbox*pow .+1)^(1/pow)
    end

    ### Returns 

    return z
end
