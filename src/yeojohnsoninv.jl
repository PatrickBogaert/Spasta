# Stats : yeojohnsoninv - inverse Yeo-Johnson monotonic power transform

""" 
    z=yeojohnsoninv(zyeo,pow)

Apply the inverse Yeo-Johnson monotonic power transform to a vector 
of values. See the `yeojohnson()` function for information about the 
initial transform.

### Arguments and returns

* zyeo : vector (n) -- previously transformed values
* pow : scalar -- power that has been used
* z : vector (n) -- values from the original distribution

### Dates & authors

* Modified June 11, 2026 -- Created February 12, 2026
* Patrick Bogaert

""" 
function yeojohnsoninv(zyeo,pow)

    ### Force zyeo to be floating numbers (avoid integer exponentiation issues)

    zyeo=Float64.(zyeo)

    ### Do unit tests and get dimensions

    (zyeo,n)=UT_z("yeojohnsoninv",zyeo)
    z=Vector{Float64}(undef,n)

    ### Index for negative and positive values

    isneg=(zyeo.<0)
    ispos=(zyeo.>=0)

    ### Case when zyeo<0
 
    if isequal(pow,2)
        z[isneg]=1 .- exp.(-zyeo[isneg])
    else
        z[isneg]= 1 .- (-(2-pow).*zyeo[isneg].+1).^(1/(2-pow)) 
    end

    ### Case when zyeo>=0

    if isequal(pow,0)
        z[ispos]=exp.(zyeo[ispos]).-1
    else
        z[ispos]=(((zyeo[ispos].*pow).+1).^(1/pow)).-1
    end

    ### Returns

    return z
end
