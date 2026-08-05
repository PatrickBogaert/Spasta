# Sanitize : UT_z - unit testing for vector of values

"""
    (z,n)=UT_z(funcname,z)

Unit tests (UT) for sanitazing the format and the consistency of a
vector of values. An adequately formatted vector is returned, 
along with information about its length.

This function is designed to be included in any function that uses 
a vector of values as positional/keyword argument. It handles all 
relevant tests, warning and error messages when needed by referring 
to the name of the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* z : vector (n) -- sample values at n locations
* n : scalar -- length of z

The funcname string is used for printing warning and error messages, 
by including for the sake of clarity the name of the caller function, 
but it can be modified as wished as it is only used for that purpose.

### Dates & authors

* Modified April 15, 2026 -- Created March 28, 2026
* Patrick Bogaert

"""
function UT_z(funcname,z)

    ### Initialize dimension

    n=0

    ### Get dimensions of z

    if !isempty(z)
        if isa(z,Number)
            n=1
            z=[z]
        elseif isa(z,Vector)
            n=length(z)
        else
            (n,_)=size(z)
            @error("$funcname : values must be given as a vector and not as an array.")
            return
        end
    end

    ### Returns

    return z,n
end
